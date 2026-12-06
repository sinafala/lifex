//! `lifex predict` and `lifex gap`: bayesLife's `e0.predict` (the female projection, from the
//! chains' draws pooled and thinned as `create.thinned.e0.mcmc` thins them), `e0.jmale.estimate`
//! and `e0.jmale.predict` (male e0 through the gap model), with bayesLife's 17 quantiles, means
//! and standard deviations of each year's trajectories.

use crate::fit::{StepTimer, load_chains, warn};
use crate::fixes::Fixes;
use crate::rundata::{self, RunData};
use crate::runfolder::{Manifest, RunDir, num};
use flate2::Compression;
use flate2::write::GzEncoder;
use lifex_core::data::align;
use lifex_core::diagnostics::mean_r;
use lifex_core::dl::DlPars;
use lifex_core::gap::{GapData, GapEstimates, GapOptions, MaleInputs, estimate, predict_male};
use lifex_core::projection::{
    BoundCounts, ChainDraws, CountryTrajectories, ProjectionError, project_female_with, quantile7,
    reconstructed_matrix, select_draws, stored_after_burnin,
};
use lifex_core::rng::{Slot, stream};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// bayesLife's quantiles (`e0pred.options("quantiles")`).
pub const QUANTILES: [f64; 17] = [
    0.0, 0.025, 0.05, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 0.95, 0.975, 1.0,
];

/// One year's summary of a country's trajectories, as `run.e0.projection.for.all.countries`
/// stores it: `quantile(x, quantiles, na.rm = TRUE)` (type 7), `mean` and `sd`.
#[derive(Clone, Debug, PartialEq)]
pub struct YearSummary {
    pub year: i32,
    pub q: [f64; 17],
    pub mean: f64,
    pub sd: f64,
}

/// R's `sd(x)`, `sqrt(var(x))`, as R's `cov.c` computes the variance on Apple Silicon: R's two-pass
/// mean, then the sum of squared deviations with each product fused into the sum (R's arm64
/// build contracts `sum += d * d` into a fused multiply-add), divided by n - 1.
pub fn sd_r(x: &[f64]) -> f64 {
    let m = mean_r(x);
    let mut sum = 0.0f64;
    for &v in x {
        let d = v - m;
        sum = d.mul_add(d, sum);
    }
    (sum / (x.len() as f64 - 1.0)).sqrt()
}

/// The summaries of one country's trajectories, year by year (`traj[t][j]`: year t, trajectory
/// j; missing values are dropped, as `na.rm = TRUE` drops them).
pub fn summarise(years: &[i32], traj: &[Vec<f64>]) -> Vec<YearSummary> {
    years
        .iter()
        .zip(traj)
        .map(|(&year, row)| {
            let x: Vec<f64> = row.iter().copied().filter(|v| !v.is_nan()).collect();
            if x.is_empty() {
                return YearSummary {
                    year,
                    q: [f64::NAN; 17],
                    mean: f64::NAN,
                    sd: f64::NAN,
                };
            }
            YearSummary {
                year,
                q: QUANTILES.map(|p| quantile7(&x, p)),
                mean: mean_r(&x),
                sd: sd_r(&x),
            }
        })
        .collect()
}

/// Writes one sex's prediction: `quantiles.csv` (long: country_code, year, quantile, e0),
/// `mean_sd.csv`, and with `trajectories` every trajectory (`trajectories.csv.gz`).
fn write_sex(
    dir: &Path,
    traj: &[CountryTrajectories],
    trajectories: bool,
    reconstructed: Option<&[(i64, i32, f64)]>,
) -> Res<()> {
    std::fs::create_dir_all(dir)?;
    let mut q = BufWriter::new(std::fs::File::create(dir.join("quantiles.csv"))?);
    let mut ms = BufWriter::new(std::fs::File::create(dir.join("mean_sd.csv"))?);
    writeln!(q, "country_code,year,quantile,e0")?;
    writeln!(ms, "country_code,year,mean,sd")?;
    for c in traj {
        for s in summarise(&c.years, &c.traj) {
            for (p, v) in QUANTILES.iter().zip(&s.q) {
                writeln!(q, "{},{},{p},{}", c.code, s.year, num(*v))?;
            }
            writeln!(ms, "{},{},{},{}", c.code, s.year, num(s.mean), num(s.sd))?;
        }
    }
    q.flush()?;
    ms.flush()?;
    if let Some(rec) = reconstructed {
        let mut f = BufWriter::new(std::fs::File::create(dir.join("reconstructed.csv"))?);
        writeln!(f, "country_code,year,e0")?;
        for (code, year, v) in rec {
            writeln!(f, "{code},{year},{}", num(*v))?;
        }
        f.flush()?;
    }
    let tp = dir.join("trajectories.csv.gz");
    if trajectories {
        let f = std::fs::File::create(&tp)?;
        let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
        writeln!(w, "country_code,year,trajectory,e0")?;
        for c in traj {
            for (t, row) in c.traj.iter().enumerate() {
                for (j, v) in row.iter().enumerate() {
                    writeln!(w, "{},{},{},{}", c.code, c.years[t], j + 1, num(*v))?;
                }
            }
        }
        w.into_inner().map_err(|e| e.to_string())?.finish()?;
    } else if tp.exists() {
        std::fs::remove_file(&tp)?;
    }
    Ok(())
}

/// Reads `trajectories.csv.gz` back, for the populations `codes` in that order.
fn read_trajectories(path: &Path, codes: &[i64]) -> Res<Vec<CountryTrajectories>> {
    let f = std::fs::File::open(path).map_err(|e| {
        format!(
            "{}: {e} (predict with --trajectories to keep the female trajectories)",
            path.display()
        )
    })?;
    let r = BufReader::new(flate2::read::GzDecoder::new(f));
    let mut out: Vec<CountryTrajectories> = codes
        .iter()
        .map(|&code| CountryTrajectories {
            code,
            years: Vec::new(),
            traj: Vec::new(),
            reconstructed: Vec::new(),
        })
        .collect();
    let index: std::collections::HashMap<i64, usize> =
        codes.iter().enumerate().map(|(i, &c)| (c, i)).collect();
    for (i, line) in r.lines().enumerate().skip(1) {
        let line = line?;
        let v: Vec<&str> = line.split(',').collect();
        if v.len() != 4 {
            return Err(format!("{}, row {}: 4 fields expected", path.display(), i + 1).into());
        }
        let code: i64 = v[0].parse()?;
        let year: i32 = v[1].parse()?;
        let j: usize = v[2].parse()?;
        let e0 = lifex_io::parse_r_number(v[3])?;
        let Some(&c) = index.get(&code) else { continue };
        let ct = &mut out[c];
        if ct.years.last() != Some(&year) {
            ct.years.push(year);
            ct.traj.push(Vec::new());
        }
        let row = ct.traj.last_mut().expect("a year");
        if row.len() + 1 != j {
            return Err(format!(
                "{}, row {}: trajectories out of order",
                path.display(),
                i + 1
            )
            .into());
        }
        row.push(e0);
    }
    for c in &out {
        if c.years.is_empty() {
            return Err(format!(
                "{}: no trajectories of population {}",
                path.display(),
                c.code
            )
            .into());
        }
    }
    Ok(out)
}

/// Reads `reconstructed.csv` back into the trajectories' `reconstructed` years.
fn read_reconstructed(path: &Path, traj: &mut [CountryTrajectories]) -> Res<()> {
    let mut rdr = csv::Reader::from_path(path).map_err(|e| format!("{}: {e}", path.display()))?;
    for rec in rdr.records() {
        let rec = rec?;
        let code: i64 = rec[0].parse()?;
        let year: i32 = rec[1].parse()?;
        let v = lifex_io::parse_r_number(&rec[2])?;
        let t = traj
            .iter_mut()
            .find(|t| t.code == code)
            .ok_or_else(|| format!("{}: population {code} is not in the run", path.display()))?;
        t.reconstructed.push((year, v));
    }
    Ok(())
}

/// The chains' draws in the projection's form.
struct Pooled {
    omega: Vec<Vec<f64>>,
    pars: Vec<Vec<Vec<DlPars>>>,
    thin: u64,
}

impl Pooled {
    fn chains(&self) -> Vec<ChainDraws<'_>> {
        self.omega
            .iter()
            .zip(&self.pars)
            .map(|(o, p)| ChainDraws {
                thin: self.thin,
                omega: o,
                countries: p.iter().map(|v| v.as_slice()).collect(),
            })
            .collect()
    }
}

fn pooled(run: &RunDir, m: &Manifest, d: &RunData) -> Res<Pooled> {
    let draws = load_chains(run, m, &d.full.codes)?;
    let nc = d.full.n_countries();
    Ok(Pooled {
        omega: draws
            .iter()
            .map(|dr| dr.world.iter().map(|w| w[12]).collect())
            .collect(),
        pars: draws
            .iter()
            .map(|dr| {
                (0..nc)
                    .map(|j| (0..dr.len()).map(|k| dr.countries[k * nc + j]).collect())
                    .collect()
            })
            .collect(),
        thin: m.chains[0].thin,
    })
}

/// The gap model's options of the run, with the fixes in force.
fn gap_options(m: &Manifest, d: &RunData, fixes: &Fixes) -> GapOptions {
    let g = &m.settings.gap;
    fixes.gap_options(&d.female, g.max_e0_eq1, g.max_e0_eq1_pred, g.gap_lim)
}

/// The male e0 of the run's populations, aligned to its years.
fn male_matrix(run: &RunDir, m: &Manifest, d: &RunData) -> Res<Vec<Vec<f64>>> {
    let p = run.input(m, "male").map_err(|_| {
        "the gap model needs male e0: give [data] male in the run's settings (or predict with \
         --no-male)"
    })?;
    let (t, _) = crate::input::read_e0(&p, None)?;
    Ok(align(&t, &d.full).map_err(|e| format!("the male file: {e}"))?)
}

/// `e0.jmale.estimate`: the gap model on the estimation populations.
pub fn estimate_gap(
    m: &Manifest,
    d: &RunData,
    male: &[Vec<f64>],
    fixes: &Fixes,
    step: &mut StepTimer,
) -> Res<(GapEstimates, GapOptions)> {
    let opts = gap_options(m, d, fixes);
    let ne = d.main.n_estimation;
    let first = d.full.years[0];
    if fixes.gap_ref_year.is_none() && first > 1953 {
        // e0.jmale.estimate's warning
        warn("Data for 1950-1955 not available. Estimation of the gap model may not be correct.");
    }
    let est = estimate(
        &GapData {
            years: &d.full.years,
            female: d.full.e0[..ne].iter().map(|v| v.as_slice()).collect(),
            male: male[..ne].iter().map(|v| v.as_slice()).collect(),
        },
        &opts,
    )?;
    step.note(format!(
        "gap model: equation 1 on {} population-years{}, equation 2's sigma {}{}; covariate year {}",
        est.n_eq1,
        if est.e0d75_dropped {
            " without (e0F - 75)+ (fix gap_min_e0d75)"
        } else {
            ""
        },
        num(est.eq2_sigma),
        if est.eq2_sigma_substituted {
            " (substituted: fix gap_eq2_sigma_fallback)"
        } else if est.eq2_sigma.is_nan() {
            " (no population-years above 83: bayesLife #11)"
        } else {
            ""
        },
        opts.ref_year.max(first)
    ));
    Ok((est, opts))
}

/// Writes `gap.csv`.
pub fn write_gap(run: &RunDir, est: &GapEstimates, opts: &GapOptions) -> Res<()> {
    let mut f = std::fs::File::create(run.file("gap.csv"))?;
    writeln!(f, "name,value")?;
    let names = ["(Intercept)", "e0.1953", "Gprev", "e0", "e0d75"];
    for (i, n) in names.iter().enumerate() {
        if i == 4 && est.e0d75_dropped {
            continue;
        }
        writeln!(f, "eq1.{n},{}", num(est.eq1_coef[i]))?;
    }
    writeln!(f, "eq1.sigma,{}", num(est.eq1_sigma))?;
    writeln!(f, "eq1.dof,{}", num(est.eq1_dof))?;
    writeln!(f, "eq1.n,{}", est.n_eq1)?;
    writeln!(f, "eq2.Gprev,{}", num(est.eq2_gprev))?;
    writeln!(f, "eq2.sigma,{}", num(est.eq2_sigma))?;
    writeln!(f, "eq2.n,{}", est.n_eq2)?;
    writeln!(f, "ref_year,{}", opts.ref_year)?;
    writeln!(
        f,
        "eq2.sigma_substituted,{}",
        if est.eq2_sigma_substituted {
            "TRUE"
        } else {
            "FALSE"
        }
    )?;
    Ok(())
}

/// Reads `gap.csv` back.
fn read_gap(run: &RunDir) -> Res<GapEstimates> {
    let p = run.file("gap.csv");
    let mut rdr = csv::Reader::from_path(&p).map_err(|e| {
        format!(
            "{}: {e} (run `lifex gap estimate` or `lifex predict` first)",
            p.display()
        )
    })?;
    let mut mm = std::collections::HashMap::new();
    for r in rdr.records() {
        let r = r?;
        mm.insert(r[0].to_string(), r[1].to_string());
    }
    let g = |k: &str| -> Res<f64> {
        Ok(lifex_io::parse_r_number(
            mm.get(k).ok_or_else(|| format!("gap.csv: {k} missing"))?,
        )?)
    };
    let dropped = !mm.contains_key("eq1.e0d75");
    Ok(GapEstimates {
        eq1_coef: [
            g("eq1.(Intercept)")?,
            g("eq1.e0.1953")?,
            g("eq1.Gprev")?,
            g("eq1.e0")?,
            if dropped { 0.0 } else { g("eq1.e0d75")? },
        ],
        eq1_sigma: g("eq1.sigma")?,
        eq1_dof: g("eq1.dof")?,
        eq2_gprev: g("eq2.Gprev")?,
        eq2_sigma: g("eq2.sigma")?,
        eq2_dof: None,
        n_eq1: g("eq1.n")? as usize,
        n_eq2: g("eq2.n")? as usize,
        e0d75_dropped: dropped,
        eq2_sigma_substituted: mm.get("eq2.sigma_substituted").is_some_and(|v| v == "TRUE"),
        tlm_iterations: 0,
    })
}

/// `.do.jmale.predict` on the female trajectories, and its check: bayesLife stops when a
/// trajectory needs equation 2 and its sigma is missing (bayesLife #11), where lifex's draws
/// would be NaN.  A female trajectory that is NaN in a year stops it too, as it stops bayesLife.
fn male_trajectories(
    d: &RunData,
    male: &[Vec<f64>],
    female: &[CountryTrajectories],
    est: &GapEstimates,
    opts: &GapOptions,
    rng: &mut lifex_core::rng::Stream,
) -> Res<Vec<CountryTrajectories>> {
    let frec = reconstructed_matrix(&d.full, female);
    let inputs: Vec<MaleInputs> = (0..d.full.n_countries())
        .map(|k| MaleInputs {
            code: d.full.codes[k],
            female: &frec[k],
            male: &male[k],
        })
        .collect();
    let (mt, _) = predict_male(
        &d.full.years,
        d.full.years.len() - 1,
        &inputs,
        female,
        est,
        opts,
        rng,
    )?;
    if est.eq2_sigma.is_nan()
        && mt
            .iter()
            .any(|c| c.traj.iter().any(|r| r.iter().any(|v| v.is_nan())))
    {
        return Err(
            "a female trajectory reaches the gap model's equation 2 (female e0 above \
                    max_e0_eq1_pred) but its sigma could not be estimated (no population-years \
                    with female e0 above max_e0_eq1): bayesLife stops here too (bayesLife issue \
                    #11); the fix gap_eq2_sigma_fallback substitutes bayesLife's annual value"
                .into(),
        );
    }
    Ok(mt)
}

/// `lifex predict`'s arguments beyond the run's settings.
#[derive(Clone, Debug, Default)]
pub struct PredictArgs {
    pub end_year: Option<i32>,
    pub burnin: Option<u64>,
    pub nr_traj: Option<usize>,
    pub seed: Option<u64>,
    pub no_male: bool,
    pub trajectories: bool,
    pub replace: bool,
    pub fixes: Vec<String>,
}

/// `lifex predict`: `e0.predict(end.year, burnin, nr.traj, seed, predict.jmale)`.
pub fn predict(dir: &Path, a: &PredictArgs) -> Res<()> {
    crate::fixes::check_for("predict", &a.fixes)?;
    let mut step = StepTimer::start("predict");
    let (run, mut m) = RunDir::open(dir)?;
    if m.chains.is_empty() {
        return Err("the run has no chains (did `lifex fit` finish?)".into());
    }
    let pdir = run.file("predictions");
    if pdir.exists() && !a.replace {
        return Err(format!(
            "Prediction in {} already exists.  Give --replace to overwrite it.",
            pdir.display()
        )
        .into());
    }
    // fixes given here act on this prediction only; the step records them
    let mut fixes = m.settings.fixes.clone();
    for f in &a.fixes {
        fixes.set_arg(f)?;
    }
    let p = &m.settings.predict;
    let end_year = a.end_year.unwrap_or(p.end_year);
    let burnin = a.burnin.unwrap_or(p.burnin);
    let nr_traj = a.nr_traj.or(p.nr_traj);
    let seed = a.seed.or(p.seed).unwrap_or(m.settings.seed());
    let jmale = p.jmale && !a.no_male;
    let keep = a.trajectories || p.trajectories;
    if end_year <= m.settings.data.present_year {
        return Err(format!(
            "end year {end_year} must be after the present year {}",
            m.settings.data.present_year
        )
        .into());
    }
    let d = rundata::load(&run, &m)?;
    let pooled = pooled(&run, &m, &d)?;
    let chains = pooled.chains();
    let stored = stored_after_burnin(&chains, burnin);
    if let Some(n) = nr_traj
        && n > stored
    {
        warn(&format!(
            "nr.traj is larger than the available MCMC sample. Only {stored} trajectories will be \
             generated."
        ));
    }
    let draws = select_draws(&chains, burnin, nr_traj).map_err(|e| match e {
        ProjectionError::NoDraws => "The number of simulations is 0. Burnin might be larger than \
                                     the number of simulated values, or # trajectories is too big."
            .to_string(),
        other => other.to_string(),
    })?;
    let mut rng = stream(seed, 0, Slot::Predict);
    let mut counts = BoundCounts::default();
    let o = &d.opts;
    let female = project_female_with(
        &d.full,
        &chains,
        &draws,
        end_year,
        &fixes.trajectory_settings(o.dl_p1, o.dl_p2),
        &mut rng,
        &mut counts,
    )?;
    if counts.nan > 0 {
        // R warns "NAs produced" once for each of these years
        warn(&nan_warning(counts.nan));
    }
    if pdir.exists() {
        std::fs::remove_dir_all(&pdir)?;
    }
    let rec: Vec<(i64, i32, f64)> = female
        .iter()
        .flat_map(|c| c.reconstructed.iter().map(move |&(y, v)| (c.code, y, v)))
        .collect();
    write_sex(&pdir.join("female"), &female, keep, Some(&rec))?;
    step.note(format!(
        "female e0 of {} populations to {end_year}: {} trajectories from {} stored draws after \
         burn-in {burnin}; seed {seed}",
        female.len(),
        draws.len(),
        stored
    ));
    if fixes.lower_bound.is_some() {
        step.note(format!(
            "lower bound: {} trajectory-years redrawn, {} set to the bound",
            counts.redraws, counts.clamped
        ));
    }
    if counts.nan > 0 {
        step.note(format!(
            "{} female trajectory-years NaN (bayesLife's \"NAs produced\"), left out of the \
             summaries",
            counts.nan
        ));
    }
    if jmale {
        if !m.inputs.contains_key("male") {
            step.note("no male e0 in the run ([data] male): the male projection is skipped");
        } else {
            let male = male_matrix(&run, &m, &d)?;
            let (est, gopts) = estimate_gap(&m, &d, &male, &fixes, &mut step)?;
            write_gap(&run, &est, &gopts)?;
            let mt = male_trajectories(&d, &male, &female, &est, &gopts, &mut rng).map_err(
                |e| -> Box<dyn std::error::Error + Send + Sync> {
                    format!(
                        "{e}\nThe female prediction is written in {}; `lifex predict --replace \
                         --no-male` makes it without the male projection.",
                        pdir.join("female").display()
                    )
                    .into()
                },
            )?;
            write_sex(&pdir.join("male"), &mt, keep, None)?;
            step.note("male e0 through the gap model (e0.jmale.predict)".to_string());
        }
    }
    step.detail("end_year", end_year);
    step.detail("burnin", burnin);
    step.detail("nr_traj", draws.len());
    step.detail("seed", seed);
    step.detail("jmale", jmale);
    step.detail("fixes", fixes.describe());
    step.detail("lower_bound_redraws", counts.redraws);
    step.detail("lower_bound_clamped", counts.clamped);
    step.detail("nan_trajectory_years", counts.nan);
    m.steps.push(step.finish());
    run.save(&m)?;
    Ok(())
}

/// The warning for `n` NaN female trajectory-years.
pub fn nan_warning(n: u64) -> String {
    format!(
        "NAs produced: {n} female trajectory-year{} NaN, the last projected year of a trajectory \
         that fell below e0 0 the year before; bayesLife does the same (issue #9), and its \
         summaries, like lifex's, leave the NaN out (na.rm = TRUE).  The male projection stops at \
         such a trajectory, as bayesLife's does.  The fix lower_bound keeps trajectories above a \
         bound; stop_negative_e0 stops the prediction instead.",
        if n == 1 { " is" } else { "s are" }
    )
}

/// `lifex gap estimate`: `e0.jmale.estimate`, written to `gap.csv`.
pub fn gap_estimate(dir: &Path, fixes_args: &[String]) -> Res<()> {
    crate::fixes::check_for("gap estimate", fixes_args)?;
    let mut step = StepTimer::start("gap estimate");
    let (run, mut m) = RunDir::open(dir)?;
    let mut fixes = m.settings.fixes.clone();
    for f in fixes_args {
        fixes.set_arg(f)?;
    }
    let d = rundata::load(&run, &m)?;
    let male = male_matrix(&run, &m, &d)?;
    let (est, gopts) = estimate_gap(&m, &d, &male, &fixes, &mut step)?;
    write_gap(&run, &est, &gopts)?;
    step.detail("fixes", fixes.describe());
    m.steps.push(step.finish());
    run.save(&m)?;
    Ok(())
}

/// `lifex gap predict`: `e0.jmale.predict` from the stored female trajectories, with the
/// estimates in `gap.csv` (estimated first if there are none).
pub fn gap_predict(dir: &Path, seed: Option<u64>, fixes_args: &[String]) -> Res<()> {
    crate::fixes::check_for("gap predict", fixes_args)?;
    let mut step = StepTimer::start("gap predict");
    let (run, mut m) = RunDir::open(dir)?;
    let mut fixes = m.settings.fixes.clone();
    for f in fixes_args {
        fixes.set_arg(f)?;
    }
    let d = rundata::load(&run, &m)?;
    let male = male_matrix(&run, &m, &d)?;
    let gopts = gap_options(&m, &d, &fixes);
    let est = if run.file("gap.csv").exists() {
        read_gap(&run)?
    } else {
        let (e, _) = estimate_gap(&m, &d, &male, &fixes, &mut step)?;
        write_gap(&run, &e, &gopts)?;
        e
    };
    let pdir = run.file("predictions");
    let mut female = read_trajectories(
        &pdir.join("female").join("trajectories.csv.gz"),
        &d.full.codes,
    )?;
    // the medians that filled the years between a population's last observation and the present
    // year: the male projection starts from female e0 in those years too
    read_reconstructed(&pdir.join("female").join("reconstructed.csv"), &mut female)?;
    // a stream of its own: e0.jmale.predict run on its own does not continue e0.predict's draws
    let seed = seed.unwrap_or(m.settings.seed());
    let mut rng = stream(seed, 1, Slot::Predict);
    let mt = male_trajectories(&d, &male, &female, &est, &gopts, &mut rng)?;
    write_sex(&pdir.join("male"), &mt, true, None)?;
    step.note(format!("male e0 of {} populations, seed {seed}", mt.len()));
    step.detail("seed", seed);
    step.detail("fixes", fixes.describe());
    m.steps.push(step.finish());
    run.save(&m)?;
    Ok(())
}
