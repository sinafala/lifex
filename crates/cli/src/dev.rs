//! The MDMx and development commands' code: `prepare`, `check-prepared`, `replay` and
//! `forecast-from-r` (MDMx's final forecast from R bayesLife's stored chains).

use crate::job;
use lifex_core::data::{Prepared, prepare};
use lifex_core::mcmc::Kernel;
use lifex_core::options::Options;
use rayon::prelude::*;
use std::fs::File;
use std::io::Write;
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// The sampler's kernel, by name.
#[derive(Clone, Copy, clap::ValueEnum)]
pub enum KernelArg {
    Fast,
    Exact,
}

pub fn kernel(k: KernelArg) -> Kernel {
    match k {
        KernelArg::Fast => Kernel::Fast,
        KernelArg::Exact => Kernel::Exact,
    }
}

pub fn kernel_name(k: KernelArg) -> &'static str {
    match k {
        KernelArg::Fast => "fast",
        KernelArg::Exact => "exact",
    }
}

pub fn load(e0: &Path, start: i32, present: i32) -> Res<Prepared> {
    let table = lifex_io::read_e0_table(e0)?;
    Ok(prepare(&table, start, present, &Options::annual())?)
}

pub fn write_prepared(p: &Prepared, out: &Path) -> Res<()> {
    std::fs::create_dir_all(out)?;
    let mut f = File::create(out.join("dldata.csv"))?;
    writeln!(f, "country_code,year,e0,dct,loess")?;
    for (j, code) in p.codes.iter().enumerate() {
        let d = &p.data[j];
        for t in 0..d.len() {
            writeln!(
                f,
                "{code},{},{:e},{:e},{:e}",
                d.years[t], d.e0[t], d.dct[t], d.loess[t]
            )?;
        }
    }
    let mut f = File::create(out.join("summary.csv"))?;
    writeln!(f, "key,value")?;
    writeln!(f, "nr_countries,{}", p.n_countries())?;
    writeln!(f, "nr_countries_estimation,{}", p.n_estimation)?;
    writeln!(f, "years,{}", p.years.len())?;
    writeln!(f, "observations,{}", p.n_observations())?;
    writeln!(f, "psi_shape,{:e}", p.psi_shape)?;
    Ok(())
}

/// Compares the prepared data with bayesLife's, country by country, bit for bit.
pub fn check_prepared(p: &Prepared, r_dldata: &Path) -> Res<()> {
    use std::collections::BTreeMap;
    let mut rdr = csv::Reader::from_path(r_dldata)?;
    // country -> (years, e0, dct, loess)
    type Rows = (Vec<i32>, Vec<f64>, Vec<f64>, Vec<f64>);
    let mut r: BTreeMap<i64, Rows> = BTreeMap::new();
    for rec in rdr.records() {
        let rec = rec?;
        let f = |i: usize| lifex_io::parse_r_number(&rec[i]);
        let code = f(0)? as i64;
        let e = r.entry(code).or_default();
        e.0.push(f(1)? as i32);
        e.1.push(f(2)?);
        e.2.push(f(3)?);
        e.3.push(f(4)?);
    }
    let (mut gains, mut identical, mut countries) = (0usize, 0usize, 0usize);
    let mut problems = Vec::new();
    for (j, code) in p.codes.iter().enumerate() {
        let d = &p.data[j];
        let Some(rr) = r.get(code) else {
            problems.push(format!("country {code}: not in bayesLife's data"));
            continue;
        };
        countries += 1;
        if rr.0 != d.years {
            problems.push(format!("country {code}: other years of gains"));
            continue;
        }
        for t in 0..d.len() {
            gains += 1;
            let same = rr.1[t].to_bits() == d.e0[t].to_bits()
                && rr.2[t].to_bits() == d.dct[t].to_bits()
                && rr.3[t].to_bits() == d.loess[t].to_bits();
            if same {
                identical += 1;
            } else if problems.len() < 20 {
                problems.push(format!(
                    "country {code}, year {}: values differ",
                    d.years[t]
                ));
            }
        }
    }
    let only_r: Vec<i64> = r.keys().filter(|c| !p.codes.contains(c)).copied().collect();
    println!(
        "{countries} countries and {gains} gains compared: {identical} bit-identical; \
         bayesLife's countries not in lifex's run: {only_r:?}"
    );
    for pr in &problems {
        println!("  {pr}");
    }
    if problems.is_empty() && identical == gains {
        Ok(())
    } else {
        Err("the prepared data differ".into())
    }
}

pub fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else if b == 0.0 {
        (a - b).abs()
    } else {
        ((a - b) / b).abs()
    }
}

/// Compares a replayed chain with R's, stored draw by stored draw: the draws agree while every
/// parameter is within `tol` (relative) of R's 15-digit value.
pub fn compare_replay(d: &lifex_core::mcmc::Draws, dir: &Path, codes: &[i64], tol: f64) -> Res<()> {
    let (rw, rc) = lifex_io::read_r_chain(dir, codes)?;
    let n = d.len().min(rw.len());
    let c = codes.len();
    let mut max_agree = 0.0f64;
    let mut first_diff: Option<(usize, String, f64, f64)> = None;
    for k in 0..n {
        let mut worst = (0.0f64, String::new(), 0.0, 0.0);
        for (j, name) in lifex_core::mcmc::WORLD_NAMES.iter().enumerate() {
            let r = rel(d.world[k][j], rw[k][j]);
            if r > worst.0 {
                worst = (r, name.to_string(), d.world[k][j], rw[k][j]);
            }
        }
        for (cj, code) in codes.iter().enumerate() {
            let ours = &d.countries[k * c + cj];
            let theirs = &rc[cj][k];
            for (j, name) in lifex_core::mcmc::COUNTRY_NAMES.iter().enumerate() {
                let r = rel(ours[j], theirs[j]);
                if r > worst.0 {
                    worst = (r, format!("{name} of {code}"), ours[j], theirs[j]);
                }
            }
        }
        if worst.0 > tol {
            first_diff = Some((k, worst.1, worst.2, worst.3));
            break;
        }
        max_agree = max_agree.max(worst.0);
    }
    match first_diff {
        None => println!(
            "replay agrees with R on all {n} stored draws (iterations 1 to {}): every parameter \
             within {max_agree:.2e} of R's 15-digit values",
            d.iters[n - 1]
        ),
        Some((k, name, a, b)) => println!(
            "replay agrees with R on stored draws 1 to {k} (iterations 1 to {}), within \
             {max_agree:.2e}; at iteration {} {name} is {a:e} in lifex, {b:e} in R",
            d.iters[k.saturating_sub(1)],
            d.iters[k]
        ),
    }
    Ok(())
}

/// The settings of an MDMx bayesLife run (`settings.json`) that the forecast needs.
#[derive(serde::Deserialize)]
pub struct JobSettings {
    pub nr_chains: usize,
    pub thin: u64,
    pub burnin: u64,
    pub seed: i32,
    pub origin: i32,
    pub end_year: i32,
    pub start_year: i32,
    #[serde(default)]
    pub extra: Vec<i64>,
    pub e0_lower: f64,
    pub e0_max_tries: usize,
    #[serde(default = "job::diag_thin")]
    pub diag_thin: u64,
}

pub fn read_estimates(path: &Path) -> Res<lifex_core::gap::GapEstimates> {
    let mut rdr = csv::Reader::from_path(path)?;
    let mut m = std::collections::HashMap::new();
    for r in rdr.records() {
        let r = r?;
        m.insert(r[0].to_string(), lifex_io::parse_r_number(&r[1])?);
    }
    let g = |k: &str| -> Res<f64> {
        m.get(k)
            .copied()
            .ok_or_else(|| format!("{k} missing").into())
    };
    Ok(lifex_core::gap::GapEstimates {
        eq1_coef: [
            g("eq1.(Intercept)")?,
            g("eq1.e0.1953")?,
            g("eq1.Gprev")?,
            g("eq1.e0")?,
            m.get("eq1.e0d75").copied().unwrap_or(0.0),
        ],
        eq1_sigma: g("eq1.sigma")?,
        eq1_dof: g("eq1.dof")?,
        eq2_gprev: g("eq2.Gprev")?,
        eq2_sigma: g("eq2.sigma")?,
        eq2_dof: None,
        n_eq1: 0,
        n_eq2: 0,
        e0d75_dropped: !m.contains_key("eq1.e0d75"),
        eq2_sigma_substituted: false,
        tlm_iterations: 0,
    })
}

/// Reads a `forecasts.csv` written by lifex (country_code, sex, year, median, q10, q90, q025, q975).
pub fn read_forecast_rows(path: &Path) -> Res<Vec<lifex_core::forecast::ForecastRow>> {
    let mut rdr = csv::Reader::from_path(path)?;
    let mut out = Vec::new();
    for r in rdr.records() {
        let r = r?;
        let sex: &'static str = match &r[1] {
            "female" => "female",
            "male" => "male",
            "both" => "both",
            other => return Err(format!("{}: sex '{other}'", path.display()).into()),
        };
        let mut q = [0.0; 5];
        for (k, v) in q.iter_mut().enumerate() {
            *v = lifex_io::parse_r_number(&r[3 + k])?;
        }
        out.push(lifex_core::forecast::ForecastRow {
            code: lifex_io::parse_r_number(&r[0])? as i64,
            sex,
            year: lifex_io::parse_r_number(&r[2])? as i32,
            q,
        });
    }
    Ok(out)
}

/// Writes the gap model's estimates as `read_estimates` reads them (and as
/// `bench/r_gap_estimates.R` writes R's), every number in its shortest exact form.
pub fn write_estimates(path: &Path, est: &lifex_core::gap::GapEstimates) -> Res<()> {
    let mut f = File::create(path)?;
    writeln!(f, "name,value")?;
    let names = ["(Intercept)", "e0.1953", "Gprev", "e0", "e0d75"];
    for (i, n) in names.iter().enumerate() {
        if i == 4 && est.e0d75_dropped {
            continue;
        }
        writeln!(f, "eq1.{n},{:e}", est.eq1_coef[i])?;
    }
    writeln!(f, "eq1.sigma,{:e}", est.eq1_sigma)?;
    writeln!(f, "eq1.dof,{:e}", est.eq1_dof)?;
    writeln!(f, "eq2.Gprev,{:e}", est.eq2_gprev)?;
    writeln!(f, "eq2.sigma,{:e}", est.eq2_sigma)?;
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub fn forecast_from_r(
    e0: &Path,
    male: &Path,
    settings: &Path,
    r_sim: &Path,
    gap_estimates: Option<&Path>,
    threads: usize,
    main_only: bool,
    seed: Option<i32>,
    out: &Path,
) -> Res<()> {
    use lifex_core::data::{align, prepare_with_extra};
    use lifex_core::forecast::{forecast_chain, summarise};
    use lifex_core::gap::{GapData, estimate};
    use lifex_core::projection::{ChainDraws, LowerBound};
    use lifex_core::rrng::RRng;
    let s: JobSettings = serde_json::from_str(&std::fs::read_to_string(settings)?)?;
    let opts = Options::annual();
    let table = lifex_io::read_e0_table(e0)?;
    let p = if main_only {
        lifex_core::data::prepare(&table, s.start_year, s.origin, &opts)?
    } else {
        prepare_with_extra(&table, s.start_year, s.origin, &opts, &s.extra)?
    };
    let male_m = align(&lifex_io::read_e0_table(male)?, &p)?;
    let gap = job::mdmx_gap_options(&table);
    let est = match gap_estimates {
        Some(f) => read_estimates(f)?,
        None => {
            let ne = p.n_estimation;
            estimate(
                &GapData {
                    years: &p.years,
                    female: p.e0[..ne].iter().map(|v| v.as_slice()).collect(),
                    male: male_m[..ne].iter().map(|v| v.as_slice()).collect(),
                },
                &gap,
            )?
        }
    };
    let mut est = est;
    if !est.eq2_sigma.is_finite() {
        est.eq2_sigma = 0.3429213;
        est.eq2_sigma_substituted = true;
    }
    let bound = Some(LowerBound {
        lower: s.e0_lower,
        max_tries: s.e0_max_tries,
    });
    let t0 = std::time::Instant::now();
    let read: Vec<lifex_io::RChain> = (1..=s.nr_chains)
        .map(|ch| lifex_io::read_r_chain(&r_sim.join(format!("mc{ch}")), &p.codes))
        .collect::<Result<_, _>>()?;
    // Raftery-Lewis on R's chains of the world fit, as MDMx's driver reports it at its last check
    // (e0.diagnose(thin = diag_thin, burnin)); bayesLife stores draws at iterations 1, thin, 2 thin...
    let ne = p.n_estimation;
    let rl_draws: Vec<lifex_core::mcmc::Draws> = read
        .iter()
        .map(|(world, countries)| {
            let n = world.len();
            let mut d = lifex_core::mcmc::Draws {
                iters: (0..n)
                    .map(|k| if k == 0 { 1 } else { k as u64 * s.thin })
                    .collect(),
                world: world.clone(),
                countries: Vec::with_capacity(n * ne),
                n_countries: ne,
            };
            for k in 0..n {
                for c in countries.iter().take(ne) {
                    d.countries.push(c[k]);
                }
            }
            d
        })
        .collect();
    let rl_refs: Vec<&lifex_core::mcmc::Draws> = rl_draws.iter().collect();
    let rl = lifex_core::raftery::e0_diagnose(
        &rl_refs,
        &p.codes[..ne],
        s.burnin,
        s.diag_thin,
        &lifex_core::raftery::RafteryOptions::default(),
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    // each chain has its own R stream (set.seed(seed + chain)), so threads change nothing
    let chains = pool.install(|| {
        read.par_iter()
            .enumerate()
            .map(|(i, (world, countries))| {
                let omega: Vec<f64> = world.iter().map(|w| w[12]).collect();
                let cd = ChainDraws {
                    thin: s.thin,
                    omega: &omega,
                    countries: countries.iter().map(|v| v.as_slice()).collect(),
                };
                let mut rng = RRng::set_seed(seed.unwrap_or(s.seed) + i as i32 + 1);
                forecast_chain(
                    &p, &male_m, &cd, s.burnin, s.end_year, bound, &est, &gap, opts.dl_p1,
                    opts.dl_p2, &mut rng,
                )
            })
            .collect::<Result<Vec<_>, _>>()
    })?;
    let (rows, low) = summarise(&chains, s.origin, s.end_year);
    std::fs::create_dir_all(out)?;
    write_estimates(&out.join("gap_estimates.csv"), &est)?;
    {
        let mut f = File::create(out.join("raftery.csv"))?;
        writeln!(f, "raftery_ok,raftery_iter_needed,note")?;
        match &rl {
            Ok(d) => writeln!(
                f,
                "{},{:e},",
                if d.green { "TRUE" } else { "FALSE" },
                d.iter_needed
            )?,
            Err(e) => match e.mdmx_note() {
                Some(note) => writeln!(f, "FALSE,NA,{note}")?,
                None => writeln!(f, "NA,NA,error: {e}")?,
            },
        }
    }
    let mut f = File::create(out.join("forecasts.csv"))?;
    writeln!(f, "country_code,sex,year,median,q10,q90,q025,q975")?;
    for r in &rows {
        let q: Vec<String> = r.q.iter().map(|v| format!("{v:e}")).collect();
        writeln!(f, "{},{},{},{}", r.code, r.sex, r.year, q.join(","))?;
    }
    let mut f = File::create(out.join("lowtail.csv"))?;
    writeln!(f, "country_code,n_traj,below20_any,below20_end")?;
    for l in &low {
        writeln!(
            f,
            "{},{},{:e},{:e}",
            l.code, l.n_traj, l.below20_any, l.below20_end
        )?;
    }
    let mut f = File::create(out.join("gap.csv"))?;
    writeln!(f, "equation,sigma,substituted,ref_year")?;
    // the reference year of MDMx's gap patch (BL-5, BL-19), 1953 without it, as MDMx's driver writes it
    let ry = gap.ref_year;
    writeln!(f, "eq1,{:e},FALSE,{ry}", est.eq1_sigma)?;
    writeln!(
        f,
        "eq2,{:e},{},{ry}",
        est.eq2_sigma,
        if est.eq2_sigma_substituted {
            "TRUE"
        } else {
            "FALSE"
        }
    )?;
    let mut f = File::create(out.join("redraws.csv"))?;
    writeln!(f, "step,chain,redraws,clamped")?;
    for (i, c) in chains.iter().enumerate() {
        writeln!(
            f,
            "final,{},{},{}",
            i + 1,
            c.counts.redraws,
            c.counts.clamped
        )?;
    }
    eprintln!(
        "forecast from R's chains: {} populations, {} chains, {} trajectories per chain, {:.1} s; written to {}",
        p.n_countries(),
        s.nr_chains,
        low.first().map_or(0, |l| l.n_traj / s.nr_chains),
        t0.elapsed().as_secs_f64(),
        out.display()
    );
    Ok(())
}
