//! `lifex run-job`: one of MDMx's bayesLife runs, done by lifex alone, as MDMx's
//! `R/bayeslife_forecast.R` does it with R:
//!
//! 1. the chains of the annual female e0 model from bayesLife's random starting values;
//! 2. MDMx's convergence loop: every world parameter but k and lambda_k with a Gelman-Rubin
//!    R-hat at most `rhat_max`, and the chains' forecasts of every population's female e0 at the
//!    check year (each chain from all its stored draws after burn-in, with common random
//!    numbers) within `tol_median` of each other for the median and `tol_bounds` for the 2.5 % and
//!    97.5 % points; otherwise the chains are extended by `iter_incr`, up to `max_loops` loops;
//! 3. the populations added after the world fit (`run.e0.mcmc.extra`);
//! 4. the gap model, and the final forecast: every chain predicts female e0 from all its stored
//!    draws after burn-in, and male e0 through the gap model; the trajectories are pooled.
//!
//! It writes MDMx's files: forecasts.csv, diagnostics.csv, gap.csv, redraws.csv, lowtail.csv,
//! timing.csv.  lifex draws its random numbers from its own seeded streams, so its chains and
//! forecasts are not R's; parity with R is statistical (see `bench/`).  The Raftery-Lewis check
//! (`e0.diagnose`, [`lifex_core::raftery`]) is reported as MDMx reports it, and, as in MDMx, not
//! used by the convergence rule.

use lifex_core::data::{Prepared, align, prepare, prepare_with_extra};
use lifex_core::diagnostics::{effective_size_chains, gelman_psrf};
use lifex_core::dl::DlPars;
use lifex_core::extra::{extra_indices, initial_extra, sample_extra_chain};
use lifex_core::forecast::{forecast_chain, summarise};
use lifex_core::gap::{GapData, GapOptions, estimate};
use lifex_core::mcmc::{
    ChainRunner, Kernel, Model, SweepConfig, WORLD_NAMES, World, initial_state,
};
use lifex_core::options::Options;
use lifex_core::projection::{
    BoundCounts, ChainDraws, LowerBound, project_female, quantile7, select_draws,
    stored_after_burnin, thinned_burnin,
};
use lifex_core::raftery::{RafteryOptions, e0_diagnose};
use lifex_core::rng::{Slot, stream};
use rayon::prelude::*;
use std::fs::File;
use std::io::Write;
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// The settings of an MDMx bayesLife run (`settings.json`).
#[derive(serde::Deserialize, Clone)]
pub struct Settings {
    pub nr_chains: usize,
    pub iter: u64,
    pub thin: u64,
    pub burnin: u64,
    pub iter_incr: u64,
    pub max_loops: usize,
    pub rhat_max: f64,
    pub tol_median: f64,
    pub tol_bounds: f64,
    pub seed: i64,
    pub origin: i32,
    pub end_year: i32,
    pub start_year: i32,
    #[serde(default)]
    pub check_year: Option<i32>,
    #[serde(default)]
    pub extra: Vec<i64>,
    pub e0_lower: f64,
    pub e0_max_tries: usize,
    #[serde(default = "yes")]
    pub jmale: bool,
    /// `e0.diagnose`'s thinning, in iterations (MDMx: 100).
    #[serde(default = "diag_thin")]
    pub diag_thin: u64,
}

pub(crate) fn diag_thin() -> u64 {
    100
}

fn yes() -> bool {
    true
}

/// What MDMx's convergence check reads: the chains' thinning and the burn-in of its predictions,
/// the seed of its common random numbers, its tolerances, Raftery-Lewis's thinning and the year
/// at which the chains' forecasts are compared.
#[derive(Clone, Debug)]
pub struct MdmxCheck {
    pub thin: u64,
    pub burnin: u64,
    pub seed: u64,
    pub rhat_max: f64,
    pub tol_median: f64,
    pub tol_bounds: f64,
    pub diag_thin: u64,
    pub check_year: i32,
    pub raftery: RafteryOptions,
}

impl MdmxCheck {
    fn from_settings(s: &Settings, check_year: i32) -> Self {
        MdmxCheck {
            thin: s.thin,
            burnin: s.burnin,
            seed: s.seed as u64,
            rhat_max: s.rhat_max,
            tol_median: s.tol_median,
            tol_bounds: s.tol_bounds,
            diag_thin: s.diag_thin,
            check_year,
            raftery: RafteryOptions::default(),
        }
    }
}

/// One row of MDMx's diagnostics.csv.
pub struct DiagRow {
    pub kind: &'static str,
    pub loop_: usize,
    pub iter: u64,
    pub name: String,
    pub rhat: f64,
    pub ess: f64,
    pub min_distinct: f64,
    pub median_spread: f64,
    pub lower_spread: f64,
    pub upper_spread: f64,
    pub n_traj: f64,
    /// Raftery-Lewis (world rows): `status["green"]`, `iter.needed`, MDMx's note.
    pub raftery_ok: Option<bool>,
    pub raftery_iter_needed: f64,
    pub note: String,
}

impl DiagRow {
    fn new(kind: &'static str, loop_: usize, iter: u64, name: String) -> Self {
        DiagRow {
            kind,
            loop_,
            iter,
            name,
            rhat: f64::NAN,
            ess: f64::NAN,
            min_distinct: f64::NAN,
            median_spread: f64::NAN,
            lower_spread: f64::NAN,
            upper_spread: f64::NAN,
            n_traj: f64::NAN,
            raftery_ok: None,
            raftery_iter_needed: f64::NAN,
            note: String::new(),
        }
    }
}

/// The chains' draws as the projection takes them.
fn chain_draws<'a>(
    r: &'a ChainRunner,
    omega: &'a [f64],
    per_country: &'a [Vec<DlPars>],
) -> ChainDraws<'a> {
    ChainDraws {
        thin: r.thin,
        omega,
        countries: per_country.iter().map(|v| v.as_slice()).collect(),
    }
}

/// A chain's country draws, country by country.
fn by_country(r: &ChainRunner) -> Vec<Vec<DlPars>> {
    let c = r.draws.n_countries;
    (0..c)
        .map(|j| {
            (0..r.draws.len())
                .map(|d| r.draws.countries[d * c + j])
                .collect()
        })
        .collect()
}

/// MDMx's convergence check after a loop.
pub fn convergence(
    s: &MdmxCheck,
    main: &Prepared,
    runners: &[ChainRunner],
    loop_: usize,
    bound: Option<LowerBound>,
    opts: &Options,
) -> Res<(Vec<DiagRow>, bool)> {
    let check_year = s.check_year;
    let iter = runners[0].iter;
    let tb = thinned_burnin(s.thin, s.burnin);
    let mut rows = Vec::new();
    let mut ok_world = true;
    // Raftery-Lewis as MDMx's driver calls it: e0.diagnose(thin = diag_thin, burnin), its two
    // known failures recorded as notes (and the check as not met), any other error fatal
    let draws: Vec<&lifex_core::mcmc::Draws> = runners.iter().map(|r| &r.draws).collect();
    let n_c = runners[0].draws.n_countries;
    let (rl_ok, rl_needed, rl_note) = match e0_diagnose(
        &draws,
        &main.codes[..n_c],
        s.burnin,
        s.diag_thin,
        &s.raftery,
    ) {
        Ok(d) => (d.green, d.iter_needed, String::new()),
        Err(e) => match e.mdmx_note() {
            Some(note) => (false, f64::NAN, note.to_string()),
            None => return Err(format!("Raftery-Lewis (e0.diagnose): {e}").into()),
        },
    };
    for (j, name) in WORLD_NAMES.iter().enumerate() {
        let chains: Vec<Vec<f64>> = runners
            .iter()
            .map(|r| {
                r.draws.world[tb.min(r.draws.len())..]
                    .iter()
                    .map(|w| w[j])
                    .collect()
            })
            .collect();
        let refs: Vec<&[f64]> = chains.iter().map(|v| v.as_slice()).collect();
        let mut row = DiagRow::new("world", loop_, iter, name.to_string());
        row.raftery_ok = Some(rl_ok);
        row.raftery_iter_needed = rl_needed;
        row.note = rl_note.clone();
        row.rhat = gelman_psrf(&refs);
        row.ess = effective_size_chains(&refs);
        row.min_distinct = chains
            .iter()
            .map(|c| {
                let mut v = c.clone();
                v.sort_by(|a, b| a.partial_cmp(b).unwrap());
                v.dedup();
                v.len() as f64
            })
            .fold(f64::INFINITY, f64::min);
        // a NaN R-hat counts as not converged, as in MDMx's rule
        let within = row.rhat <= s.rhat_max;
        if *name != "k" && *name != "lambda.k" && !within {
            ok_world = false;
        }
        rows.push(row);
    }
    // the chains' forecasts at the check year, with common random numbers
    let ends: Vec<Vec<Vec<f64>>> = runners
        .par_iter()
        .map(|r| -> Res<Vec<Vec<f64>>> {
            let omega: Vec<f64> = r.draws.world.iter().map(|w| w[12]).collect();
            let pc = by_country(r);
            let cd = chain_draws(r, &omega, &pc);
            let chains = std::slice::from_ref(&cd);
            let all = stored_after_burnin(chains, s.burnin);
            let draws = select_draws(chains, s.burnin, Some(all))?;
            let mut rng = stream(s.seed, 0, Slot::Predict);
            let mut counts = BoundCounts::default();
            let traj = project_female(
                main,
                chains,
                &draws,
                check_year,
                opts.dl_p1,
                opts.dl_p2,
                bound,
                &mut rng,
                &mut counts,
            )?;
            Ok(traj
                .into_iter()
                .take(main.n_estimation)
                .map(|t| t.traj.last().cloned().unwrap_or_default())
                .collect())
        })
        .collect::<Result<_, _>>()?;
    let mut ok_fc = true;
    for (k, &code) in main.codes.iter().take(main.n_estimation).enumerate() {
        let spread = |p: f64| -> f64 {
            let q: Vec<f64> = ends.iter().map(|e| quantile7(&e[k], p)).collect();
            q.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
                - q.iter().cloned().fold(f64::INFINITY, f64::min)
        };
        let mut row = DiagRow::new("forecast", loop_, iter, code.to_string());
        row.median_spread = spread(0.5);
        row.lower_spread = spread(0.025);
        row.upper_spread = spread(0.975);
        row.n_traj = ends[0][k].len() as f64;
        if !(row.median_spread <= s.tol_median
            && row.lower_spread <= s.tol_bounds
            && row.upper_spread <= s.tol_bounds)
        {
            ok_fc = false;
        }
        rows.push(row);
    }
    Ok((rows, ok_world && ok_fc))
}

/// Runs one job and writes MDMx's files to `out`.
pub fn run_job(e0: &Path, male: &Path, settings: &Path, threads: usize, out: &Path) -> Res<()> {
    let s: Settings = serde_json::from_str(&std::fs::read_to_string(settings)?)?;
    let opts = Options::annual();
    let table = lifex_io::read_e0_table(e0)?;
    let main = prepare(&table, s.start_year, s.origin, &opts)?;
    let model = Model::new(&main, &opts);
    let nc = s.nr_chains;
    let seed = s.seed as u64;
    let bound = Some(LowerBound {
        lower: s.e0_lower,
        max_tries: s.e0_max_tries,
    });
    let check_year = s.check_year.unwrap_or(s.end_year);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    let cfg = SweepConfig {
        kernel: Kernel::Fast,
        parallel: threads > nc,
    };
    let mut timing: Vec<(String, f64)> = Vec::new();
    let mut runners: Vec<ChainRunner> = (0..nc)
        .map(|c| {
            ChainRunner::new(
                &model,
                initial_state(&model, seed, c, nc),
                s.thin,
                seed,
                c,
                cfg,
            )
        })
        .collect();
    let t0 = std::time::Instant::now();
    pool.install(|| {
        runners
            .par_iter_mut()
            .try_for_each(|r| r.advance(&model, s.iter - 1))
    })?;
    timing.push(("mcmc".into(), t0.elapsed().as_secs_f64()));
    let mut diag: Vec<DiagRow> = Vec::new();
    let mut converged = false;
    let check = MdmxCheck::from_settings(&s, check_year);
    for loop_ in 1..=s.max_loops {
        let t0 = std::time::Instant::now();
        let (rows, ok) =
            pool.install(|| convergence(&check, &main, &runners, loop_, bound, &opts))?;
        timing.push((format!("check {loop_}"), t0.elapsed().as_secs_f64()));
        diag.extend(rows);
        converged = ok;
        if ok || loop_ == s.max_loops {
            break;
        }
        let t0 = std::time::Instant::now();
        pool.install(|| {
            runners
                .par_iter_mut()
                .try_for_each(|r| r.advance(&model, s.iter_incr))
        })?;
        timing.push((format!("continue {loop_}"), t0.elapsed().as_secs_f64()));
    }
    let last_loop = diag.last().map_or(1, |d| d.loop_);
    let last_iter = runners[0].iter;

    // the populations added after the world fit
    let full = prepare_with_extra(&table, s.start_year, s.origin, &opts, &s.extra)?;
    let full_model = Model::new(&full, &opts);
    let (replace, new) = extra_indices(main.n_estimation, main.n_countries(), full.n_countries());
    let added: Vec<usize> = replace.iter().chain(&new).copied().collect();
    let tb = thinned_burnin(s.thin, s.burnin);
    let mut per_chain: Vec<Vec<Vec<DlPars>>> = runners.iter().map(by_country).collect();
    for pc in per_chain.iter_mut() {
        pc.resize(full.n_countries(), Vec::new());
    }
    if !added.is_empty() {
        let t0 = std::time::Instant::now();
        let world_pool: Vec<World> = runners
            .iter()
            .flat_map(|r| {
                r.draws.world[tb.min(r.draws.len())..]
                    .iter()
                    .map(World::from_array)
            })
            .collect();
        // bayesLife picks every chain's world draws from chain 1's (bayesLife issue #12)
        let pick_from = runners[0].draws.len() - tb.min(runners[0].draws.len());
        let samples: Vec<Vec<Vec<DlPars>>> = pool.install(|| {
            runners
                .par_iter()
                .enumerate()
                .map(|(c, r)| -> Res<Vec<Vec<DlPars>>> {
                    let mut rng = stream(seed, c, Slot::Extra);
                    let init = initial_extra(&full_model, &replace, &new, &mut rng);
                    let mut ev = Default::default();
                    Ok(sample_extra_chain(
                        &full_model,
                        &added,
                        &world_pool,
                        pick_from,
                        r.draws.len(),
                        &init,
                        Kernel::Fast,
                        &mut rng,
                        &mut ev,
                    )?)
                })
                .collect::<Result<_, _>>()
        })?;
        for (c, smp) in samples.into_iter().enumerate() {
            for (k, &idx) in added.iter().enumerate() {
                per_chain[c][idx] = smp.iter().map(|d| d[k]).collect();
            }
        }
        timing.push(("extra".into(), t0.elapsed().as_secs_f64()));
    }

    // the gap model and the final forecast
    let t0 = std::time::Instant::now();
    let male_m = align(&lifex_io::read_e0_table(male)?, &full)?;
    let gap = mdmx_gap_options(&table);
    let ne = main.n_estimation;
    let est = estimate(
        &GapData {
            years: &full.years,
            female: full.e0[..ne].iter().map(|v| v.as_slice()).collect(),
            male: male_m[..ne].iter().map(|v| v.as_slice()).collect(),
        },
        &gap,
    )?;
    let chains = pool.install(|| {
        runners
            .par_iter()
            .enumerate()
            .map(|(c, r)| {
                let omega: Vec<f64> = r.draws.world.iter().map(|w| w[12]).collect();
                let cd = chain_draws(r, &omega, &per_chain[c]);
                let mut rng = stream(seed, c, Slot::Predict);
                forecast_chain(
                    &full, &male_m, &cd, s.burnin, s.end_year, bound, &est, &gap, opts.dl_p1,
                    opts.dl_p2, &mut rng,
                )
            })
            .collect::<Result<Vec<_>, _>>()
    })?;
    let (rows, low) = summarise(&chains, s.origin, s.end_year);
    timing.push(("predict".into(), t0.elapsed().as_secs_f64()));

    std::fs::create_dir_all(out)?;
    let mut f = File::create(out.join("forecasts.csv"))?;
    writeln!(f, "country_code,sex,year,median,q10,q90,q025,q975")?;
    for r in &rows {
        if !s.jmale && r.sex != "female" {
            continue;
        }
        let q: Vec<String> = r.q.iter().map(|v| format!("{v:e}")).collect();
        writeln!(f, "{},{},{},{}", r.code, r.sex, r.year, q.join(","))?;
    }
    let mut f = File::create(out.join("diagnostics.csv"))?;
    write_diag_rows(&mut f, &diag, last_loop, converged)?;
    writeln!(
        f,
        "final,{last_loop},{last_iter},trajectories,NA,NA,NA,NA,NA,NA,,NA,NA,{},{}",
        low.first().map_or(0, |l| l.n_traj),
        if converged { "TRUE" } else { "FALSE" }
    )?;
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
    writeln!(f, "eq1,{:e},FALSE,{}", est.eq1_sigma, gap.ref_year)?;
    writeln!(
        f,
        "eq2,{:e},{},{}",
        est.eq2_sigma,
        if est.eq2_sigma_substituted {
            "TRUE"
        } else {
            "FALSE"
        },
        gap.ref_year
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
    let mut f = File::create(out.join("timing.csv"))?;
    writeln!(f, "step,seconds")?;
    for (step, sec) in &timing {
        writeln!(f, "{step},{sec}")?;
    }
    eprintln!(
        "run-job: {} populations ({} in the world fit), {} chains of {} iterations, {} loop(s), converged {}; {} trajectories per chain; {:.1} s in all",
        full.n_countries(),
        main.n_estimation,
        nc,
        last_iter,
        last_loop,
        converged,
        low.first().map_or(0, |l| l.n_traj / nc),
        timing.iter().map(|t| t.1).sum::<f64>()
    );
    Ok(())
}

/// Writes MDMx's diagnostics rows (`diagnostics.csv` without its final row), with their header.
pub fn write_diag_rows(
    f: &mut dyn Write,
    diag: &[DiagRow],
    last_loop: usize,
    converged: bool,
) -> std::io::Result<()> {
    let num = |v: f64| {
        if v.is_nan() {
            "NA".to_string()
        } else {
            format!("{v:e}")
        }
    };
    writeln!(
        f,
        "kind,loop,iter,name,rhat,ess,min_distinct,median_spread,raftery_ok,raftery_iter_needed,note,lower_spread,upper_spread,n_traj,converged"
    )?;
    for d in diag {
        let conv = d.loop_ == last_loop && converged;
        writeln!(
            f,
            "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            d.kind,
            d.loop_,
            d.iter,
            d.name,
            num(d.rhat),
            num(d.ess),
            num(d.min_distinct),
            num(d.median_spread),
            match d.raftery_ok {
                Some(true) => "TRUE",
                Some(false) => "FALSE",
                None => "NA",
            },
            num(d.raftery_iter_needed),
            d.note,
            num(d.lower_spread),
            num(d.upper_spread),
            num(d.n_traj),
            if conv { "TRUE" } else { "FALSE" }
        )?;
    }
    Ok(())
}

/// MDMx's gap-model settings (`R/bayeslife_forecast.R`): equation 2's sigma substituted when it
/// cannot be estimated; and MDMx's patches (BL-5 and BL-6, a fix of bayesLife issues #10 and #11)
/// when bayesLife's covariate year, max(1953, the file's first year), is observed in fewer than
/// half of the file's populations (always before 1953; in WPP's 50-year windows from 2005, BL-19),
/// with the latest first observed year of the file's populations as the covariate year.
pub fn mdmx_gap_options(table: &lifex_core::data::E0Table) -> GapOptions {
    let fallback = Some(0.3429213);
    let bl_year = table.years.first().map_or(1953, |&y| y.max(1953));
    let share = match table.years.iter().position(|&y| y == bl_year) {
        Some(j) if !table.values.is_empty() => {
            let seen = table.values.iter().filter(|v| !v[j].is_nan()).count();
            seen as f64 / table.values.len() as f64
        }
        _ => 0.0,
    };
    if share < 0.5 {
        let first_obs = table
            .values
            .iter()
            .map(|v| table.years[v.iter().position(|x| !x.is_nan()).unwrap_or(0)])
            .max()
            .unwrap_or(1953);
        GapOptions {
            eq2_sigma_fallback: fallback,
            ..GapOptions::mdmx(first_obs)
        }
    } else {
        GapOptions {
            eq2_sigma_fallback: fallback,
            ..Default::default()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::mdmx_gap_options;
    use lifex_core::data::E0Table;

    fn table(first_year: i32, rows: &[&[f64]]) -> E0Table {
        let n = rows[0].len();
        E0Table {
            codes: (1..=rows.len() as i64).collect(),
            names: rows.iter().map(|_| "x".to_string()).collect(),
            include_codes: vec![2; rows.len()],
            last_observed: vec![None; rows.len()],
            years: (first_year..first_year + n as i32).collect(),
            values: rows.iter().map(|r| r.to_vec()).collect(),
        }
    }

    #[test]
    fn gap_patches_follow_mdmx_rule() {
        let nan = f64::NAN;
        // data ending before 1953: patched, with the latest first observed year
        let t = table(1900, &[&[50.0, 51.0, 52.0], &[nan, 50.0, 51.0]]);
        let g = mdmx_gap_options(&t);
        assert_eq!(g.ref_year, 1901);
        assert_eq!(g.min_n_e0d75, Some(10));
        // 1953 observed in every population: bayesLife's settings
        let t = table(1952, &[&[70.0, 70.5], &[69.0, 69.5]]);
        let g = mdmx_gap_options(&t);
        assert_eq!((g.ref_year, g.min_n_e0d75), (1953, None));
        // a window starting in 1960 whose first year is observed in one population of three (BL-19)
        let t = table(1960, &[&[70.0, 70.5], &[nan, 71.0], &[nan, 72.0]]);
        let g = mdmx_gap_options(&t);
        assert_eq!((g.ref_year, g.min_n_e0d75), (1961, Some(10)));
        // equation 2's sigma is always substituted when it cannot be estimated
        assert_eq!(g.eq2_sigma_fallback, Some(0.3429213));
    }
}
