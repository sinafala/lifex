//! `lifex fit` and `lifex continue`: bayesLife's `run.e0.mcmc` and `continue.e0.mcmc`, with a
//! convergence rule.
//!
//! Each chain draws from lifex's own random streams, derived from the run's seed and the chain,
//! so the draws do not depend on the number of threads, and a chain continued later goes on
//! exactly as if it had run without stopping: its state and its streams' positions are saved in
//! `chains/<k>/state.json`.

use crate::config::{Convergence, Settings};
use crate::diagnose;
use crate::job::{DiagRow, MdmxCheck, convergence, write_diag_rows};
use crate::rundata::{self, RunData};
use crate::runfolder::{
    ChainInfo, Manifest, RunDir, Step, fresh_seed, now_utc, read_chain, read_state, restore_runner,
    save_state, write_chain,
};
use crate::version::BuildInfo;
use lifex_core::mcmc::{ChainRunner, Model, SweepConfig, initial_state};
use lifex_core::raftery::RafteryOptions;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// The number of threads: the setting, else one per chain, at most the cores.
pub fn threads(setting: Option<usize>, chains: usize) -> usize {
    setting.unwrap_or_else(|| {
        let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
        chains.clamp(1, cores)
    })
}

pub fn pool(n: usize) -> Res<rayon::ThreadPool> {
    Ok(rayon::ThreadPoolBuilder::new().num_threads(n).build()?)
}

/// The sweep's configuration: the countries of an iteration in parallel when there are more
/// threads than chains (the draws do not change).
pub fn sweep_config(s: &Settings, threads: usize, chains: usize) -> SweepConfig {
    SweepConfig {
        kernel: s.mcmc.kernel.kernel(),
        parallel: threads > chains,
    }
}

/// Prints a warning, as bayesLife's `warning()` does.
pub fn warn(msg: &str) {
    eprintln!("lifex: warning: {msg}");
}

/// A step's record, begun.
pub struct StepTimer {
    command: String,
    started: String,
    t0: std::time::Instant,
    pub notes: Vec<String>,
    pub details: BTreeMap<String, serde_json::Value>,
}

impl StepTimer {
    pub fn start(command: &str) -> Self {
        StepTimer {
            command: command.to_string(),
            started: now_utc(),
            t0: std::time::Instant::now(),
            notes: Vec::new(),
            details: BTreeMap::new(),
        }
    }
    pub fn note(&mut self, s: impl Into<String>) {
        let s = s.into();
        eprintln!("lifex: {s}");
        self.notes.push(s);
    }
    pub fn detail(&mut self, k: &str, v: impl serde::Serialize) {
        self.details.insert(
            k.to_string(),
            serde_json::to_value(v).expect("serialisable"),
        );
    }
    pub fn finish(self) -> Step {
        let b = BuildInfo::current();
        Step {
            command: self.command,
            started: self.started,
            seconds: self.t0.elapsed().as_secs_f64(),
            lifex: format!("{} ({})", b.version, b.commit),
            notes: self.notes,
            details: self.details,
        }
    }
}

/// Creates a run folder from settings: copies the inputs, writes the manifest, the populations
/// and the prepared data.  Returns the folder, its manifest and its data.
pub fn create_run(
    settings: Settings,
    out: &Path,
    replace: bool,
    toml: Option<&Path>,
) -> Res<(RunDir, Manifest, RunData)> {
    let seed = settings.mcmc.seed.unwrap_or_else(fresh_seed);
    // read and prepare everything before the folder is made, so that a bad input leaves nothing
    // behind
    let (female_raw, format) = crate::input::read_e0(&settings.data.female, settings.data.format)?;
    crate::input::check_include_codes(&female_raw, &settings.data.female)?;
    // the manifest records the values in force
    let settings = settings.with_defaults(seed, format)?;
    let d = &settings.data;
    rundata::check_inputs(&settings)?;
    let run = RunDir::create(out, replace)?;
    let mut inputs = BTreeMap::new();
    inputs.insert("female".to_string(), run.copy_input("female", &d.female)?);
    for (role, p) in [
        ("male", &d.male),
        ("country_overwrites", &d.country_overwrites),
        ("supplemental", &d.supplemental),
    ] {
        if let Some(p) = p {
            inputs.insert(role.to_string(), run.copy_input(role, p)?);
        }
    }
    if let Some(t) = toml {
        std::fs::copy(t, run.file("run.toml"))?;
    }
    let manifest = Manifest {
        layout: crate::runfolder::LAYOUT_VERSION,
        lifex: BuildInfo::current(),
        created: now_utc(),
        settings,
        inputs,
        chains: Vec::new(),
        extra_steps: Vec::new(),
        steps: Vec::new(),
    };
    run.save(&manifest)?;
    let data = rundata::load(&run, &manifest)?;
    rundata::write_populations(&run, &data, &female_raw)?;
    rundata::write_prepared(&run, &data.full)?;
    Ok((run, manifest, data))
}

/// Writes every chain's draws from stored draw `from[k]` on, and its state.
pub fn save_chains(
    run: &RunDir,
    runners: &[ChainRunner],
    codes: &[i64],
    from: &[usize],
) -> Res<()> {
    runners
        .par_iter()
        .enumerate()
        .try_for_each(|(k, r)| -> Res<()> {
            let dir = run.chain_dir(k);
            write_chain(&dir, &r.draws, codes, from[k])?;
            save_state(&dir, r, codes)
        })
}

fn chain_info(runners: &[ChainRunner]) -> Vec<ChainInfo> {
    runners
        .iter()
        .enumerate()
        .map(|(k, r)| ChainInfo {
            chain: k + 1,
            iter: r.iter,
            thin: r.thin,
            stored_draws: r.draws.len(),
        })
        .collect()
}

/// bayesLife's `iter = "auto"` loop after a first run: `e0.diagnose(thin, burnin)`; while it is
/// not green (or fails), `continue.e0.mcmc(iter = iter_incr)` and diagnose again, at most
/// `max_loops` diagnoses in all.  Returns the rows of `convergence.csv` and the last diagnosis.
#[allow(clippy::too_many_arguments)]
fn auto_loop(
    run: &RunDir,
    m: &Manifest,
    model: &Model,
    runners: &mut [ChainRunner],
    codes: &[i64],
    pool: &rayon::ThreadPool,
    step: &mut StepTimer,
    first_loop: usize,
) -> Res<Vec<String>> {
    let a = &m.settings.mcmc.auto;
    let skip = m.settings.fixes.raftery_skip_constant;
    let mut rows = Vec::new();
    let mut loop_ = first_loop;
    loop {
        let draws: Vec<&lifex_core::mcmc::Draws> = runners.iter().map(|r| &r.draws).collect();
        let rl = diagnose::raftery(&draws, codes, a.burnin, a.thin, skip);
        let v = diagnose::Verdict::from(&rl, a.burnin, a.thin);
        rows.push(format!(
            "{loop_},{},{},{},{},{}",
            runners[0].iter,
            v.status,
            v.iter_needed.map_or("NA".into(), crate::runfolder::num),
            v.use_nr_traj.map_or("NA".into(), |x| x.to_string()),
            crate::rundata::csv_text(v.error.as_deref().unwrap_or(""))
        ));
        let green = matches!(&rl, Ok(d) if d.green);
        step.note(format!(
            "check {loop_} at {} iterations: Raftery-Lewis {}",
            runners[0].iter,
            match &rl {
                Ok(d) if d.green => "converged (green)".to_string(),
                Ok(d) => format!(
                    "not converged (red), {} more iterations needed",
                    d.iter_needed
                ),
                Err(e) => format!("failed ({e}), counted as not converged as bayesLife does"),
            }
        ));
        if green || loop_ >= a.max_loops {
            diagnose::write(
                run,
                &draws,
                codes,
                m.settings.mcmc.thin,
                a.burnin,
                a.thin,
                &rl,
            )?;
            break;
        }
        pool.install(|| {
            runners
                .par_iter_mut()
                .try_for_each(|r| r.advance(model, a.iter_incr))
        })?;
        loop_ += 1;
    }
    Ok(rows)
}

/// MDMx's loop after a first run (`R/bayeslife_forecast.R`, as `run-job` does it).
fn mdmx_loop(
    m: &Manifest,
    data: &RunData,
    runners: &mut [ChainRunner],
    pool: &rayon::ThreadPool,
    model: &Model,
    step: &mut StepTimer,
) -> Res<(Vec<DiagRow>, usize, bool)> {
    let s = &m.settings;
    let x = &s.mcmc.mdmx;
    let check = MdmxCheck {
        thin: s.mcmc.thin,
        burnin: x.burnin.unwrap_or(s.predict.burnin),
        seed: s.seed(),
        rhat_max: x.rhat_max,
        tol_median: x.tol_median,
        tol_bounds: x.tol_bounds,
        diag_thin: x.diag_thin,
        check_year: x.check_year.unwrap_or(s.predict.end_year),
        raftery: RafteryOptions {
            fix_bayestfr_15: s.fixes.raftery_skip_constant,
            ..Default::default()
        },
    };
    let bound = s.fixes.bound();
    let mut diag = Vec::new();
    let mut converged = false;
    let mut last = 1;
    for loop_ in 1..=x.max_loops {
        let (rows, ok) =
            pool.install(|| convergence(&check, &data.main, runners, loop_, bound, &data.opts))?;
        diag.extend(rows);
        converged = ok;
        last = loop_;
        step.note(format!(
            "MDMx's check {loop_} at {} iterations: {}",
            runners[0].iter,
            if ok { "converged" } else { "not converged" }
        ));
        if ok || loop_ == x.max_loops {
            break;
        }
        pool.install(|| {
            runners
                .par_iter_mut()
                .try_for_each(|r| r.advance(model, x.iter_incr))
        })?;
    }
    Ok((diag, last, converged))
}

/// `lifex fit`: creates the run folder and runs the chains with the settings' convergence rule.
pub fn fit(settings: Settings, out: &Path, replace: bool, toml: Option<&Path>) -> Res<PathBuf> {
    let mut step = StepTimer::start("fit");
    let (run, mut m, data) = create_run(settings, out, replace, toml)?;
    let s = m.settings.clone();
    let seed = s.seed();
    let (mut iter, nc) = s.first_run();
    let thin = s.mcmc.thin;
    if iter < thin {
        // run.e0.mcmc's mcmc.run.chain.e0
        warn(&format!(
            "Argument iter is smaller than thin. Adjusted to {thin}."
        ));
        iter = thin;
    }
    for w in data.opts.ini_warnings(nc) {
        warn(&w);
    }
    if !data.hiv.is_empty() {
        step.note(format!(
            "{} countries with include code 3 {}: {:?}",
            data.hiv.len(),
            if s.data.include_hiv_countries {
                "join the estimation (include_hiv_countries = true)"
            } else {
                "are left out (bayesLife's default; set include_hiv_countries = true to include them)"
            },
            data.hiv
        ));
    }
    if let Some(f) = &s.data.country_overwrites {
        step.note(bounds_note(
            f,
            &data.opts.country_overwrites,
            &data.main.codes,
        ));
    }
    let model = Model::new(&data.main, &data.opts);
    let nthreads = threads(s.mcmc.threads, nc);
    let pool = pool(nthreads)?;
    let cfg = sweep_config(&s, nthreads, nc);
    step.note(format!(
        "{} populations ({} in the estimation), {} gains; {nc} chains of {iter} iterations, thin \
         {thin}, seed {seed}, {nthreads} threads, {} kernel, convergence {}",
        data.main.n_countries(),
        data.main.n_estimation,
        data.main.n_observations(),
        s.mcmc.kernel.name(),
        s.convergence().name()
    ));
    for f in s.fixes.describe() {
        step.note(format!("fix in force: {f}"));
    }
    let mut runners: Vec<ChainRunner> = (0..nc)
        .map(|c| {
            ChainRunner::new(
                &model,
                initial_state(&model, seed, c, nc),
                thin,
                seed,
                c,
                cfg,
            )
        })
        .collect();
    pool.install(|| {
        runners
            .par_iter_mut()
            .try_for_each(|r| r.advance(&model, iter - 1))
    })?;
    let codes = data.main.codes.clone();
    match s.convergence() {
        Convergence::None => {}
        Convergence::BayeslifeAuto => {
            let rows = auto_loop(&run, &m, &model, &mut runners, &codes, &pool, &mut step, 1)?;
            write_auto_rows(&run, &rows, false)?;
        }
        Convergence::Mdmx => {
            let (diag, last, converged) =
                mdmx_loop(&m, &data, &mut runners, &pool, &model, &mut step)?;
            let mut f = std::fs::File::create(run.file("convergence_mdmx.csv"))?;
            write_diag_rows(&mut f, &diag, last, converged)?;
        }
    }
    save_chains(&run, &runners, &codes, &vec![0; nc])?;
    m.chains = chain_info(&runners);
    step.detail("seed", seed);
    step.detail("iterations", runners[0].iter);
    step.detail("threads", nthreads);
    step.detail("fixes", s.fixes.describe());
    let ev = runners
        .iter()
        .fold(lifex_core::samplers::Events::default(), |mut a, r| {
            a.add(&r.events);
            a
        });
    step.detail("events", crate::runfolder::events_array(&ev));
    step.note(format!(
        "{nc} chains, {} iterations each, {} stored draws each, written to {}",
        runners[0].iter,
        runners[0].draws.len(),
        run.path.display()
    ));
    m.steps.push(step.finish());
    run.save(&m)?;
    Ok(run.path.clone())
}

/// The line `fit` prints when per-country bounds (`country_overwrites`) are in force: which
/// populations of the run they change and which bounds, and how many rows are ignored because
/// their population is not in the run (as bayesLife ignores them).
fn bounds_note(
    file: &Path,
    rows: &[lifex_core::options::CountryOverwrite],
    codes: &[i64],
) -> String {
    use lifex_core::options::{CountryBounds, Side};
    let mut set: Vec<i64> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut ignored = 0;
    for r in rows {
        if !codes.contains(&r.code) {
            ignored += 1;
            continue;
        }
        let mut any = false;
        for par in 0..6 {
            for (side, v) in [(Side::Low, r.low[par]), (Side::Up, r.up[par])] {
                if v.is_some() {
                    any = true;
                    let n = CountryBounds::r_name(par, side);
                    if !names.contains(&n) {
                        names.push(n);
                    }
                }
            }
        }
        if any && !set.contains(&r.code) {
            set.push(r.code);
        }
    }
    let mut note = format!(
        "per-country bounds (country_overwrites, {}): {} {} of the run ({:?}), bounds {}",
        file.file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into_owned()),
        set.len(),
        if set.len() == 1 {
            "population"
        } else {
            "populations"
        },
        set,
        if names.is_empty() {
            "none".to_string()
        } else {
            names.join(", ")
        }
    );
    if ignored > 0 {
        note += &format!(
            "; {ignored} {} of populations not in the run ignored, as in bayesLife",
            if ignored == 1 { "row" } else { "rows" }
        );
    }
    note
}

fn write_auto_rows(run: &RunDir, rows: &[String], append: bool) -> Res<()> {
    let p = run.file("convergence.csv");
    let mut f = if append && p.exists() {
        std::fs::OpenOptions::new().append(true).open(&p)?
    } else {
        let mut f = std::fs::File::create(&p)?;
        writeln!(f, "loop,iter,status,iter_needed,use_nr_traj,error")?;
        f
    };
    for r in rows {
        writeln!(f, "{r}")?;
    }
    Ok(())
}

/// Loads a run's chains (the world fit's populations, or every population with `full`).
pub fn load_chains(run: &RunDir, m: &Manifest, codes: &[i64]) -> Res<Vec<lifex_core::mcmc::Draws>> {
    (0..m.chains.len())
        .into_par_iter()
        .map(|k| read_chain(&run.chain_dir(k), codes))
        .collect()
}

/// `lifex continue`: `continue.e0.mcmc(iter)` on every chain, or with `auto` bayesLife's loop.
pub fn continue_run(dir: &Path, iter: ContinueIter, threads_arg: Option<usize>) -> Res<()> {
    let mut step = StepTimer::start("continue");
    let (run, mut m) = RunDir::open(dir)?;
    if !m.extra_steps.is_empty() {
        return Err(
            "this run has populations added by `lifex extra`; continue the chains before \
                    adding populations (bayesLife would sample the added populations with the \
                    world fit, which lifex does not port)"
                .into(),
        );
    }
    if m.chains.is_empty() {
        return Err("the run has no chains (did `lifex fit` finish?)".into());
    }
    let data = rundata::load(&run, &m)?;
    let model = Model::new(&data.main, &data.opts);
    let s = m.settings.clone();
    let seed = s.seed();
    let nc = m.chains.len();
    let nthreads = threads(threads_arg.or(s.mcmc.threads), nc);
    let pool = pool(nthreads)?;
    let cfg = sweep_config(&s, nthreads, nc);
    let codes = data.main.codes.clone();
    let draws = load_chains(&run, &m, &codes)?;
    let mut runners: Vec<ChainRunner> = draws
        .into_iter()
        .enumerate()
        .map(|(k, d)| {
            let st = read_state(&run.chain_dir(k))?;
            if st.country_codes != codes {
                return Err("chains/state.json: the populations differ from the run's".into());
            }
            restore_runner(&model, &st, d, seed, k, cfg)
        })
        .collect::<Res<_>>()?;
    let from: Vec<usize> = runners.iter().map(|r| r.draws.len()).collect();
    match iter {
        ContinueIter::N(n) => {
            step.note(format!(
                "{nc} chains continued from {} by {n} iterations",
                runners[0].iter
            ));
            pool.install(|| {
                runners
                    .par_iter_mut()
                    .try_for_each(|r| r.advance(&model, n))
            })?;
            step.detail("iter", n);
        }
        ContinueIter::Auto => {
            let fi: Vec<u64> = runners.iter().map(|r| r.iter).collect();
            if fi.iter().any(|&i| i != fi[0]) {
                return Err(
                    "All chains must be of the same length if the \"auto\" option is used.".into(),
                );
            }
            pool.install(|| {
                runners
                    .par_iter_mut()
                    .try_for_each(|r| r.advance(&model, s.mcmc.auto.iter_incr))
            })?;
            let rows = auto_loop(&run, &m, &model, &mut runners, &codes, &pool, &mut step, 1)?;
            write_auto_rows(&run, &rows, true)?;
            step.detail("iter", "auto");
        }
    }
    save_chains(&run, &runners, &codes, &from)?;
    m.chains = chain_info(&runners);
    step.note(format!(
        "{nc} chains now at {} iterations, {} stored draws each",
        runners[0].iter,
        runners[0].draws.len()
    ));
    m.steps.push(step.finish());
    run.save(&m)?;
    Ok(())
}

/// `lifex continue --iter`: a number of iterations, or `auto`.
#[derive(Clone, Copy, Debug)]
pub enum ContinueIter {
    N(u64),
    Auto,
}

impl std::str::FromStr for ContinueIter {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        if s == "auto" {
            return Ok(ContinueIter::Auto);
        }
        match s.parse::<u64>() {
            Ok(n) if n > 0 => Ok(ContinueIter::N(n)),
            _ => Err("give a positive number of iterations, or auto".into()),
        }
    }
}
