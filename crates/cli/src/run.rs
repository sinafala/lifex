//! `lifex run`: a whole run from one TOML file, as an R script calls bayesLife's functions in
//! turn: `run.e0.mcmc` (with its convergence rule), `run.e0.mcmc.extra` if `[extra]` is given,
//! `e0.diagnose`, and `e0.predict` with the male projection.

use crate::config::Settings;
use crate::fit::{StepTimer, load_chains};
use crate::rundata;
use crate::runfolder::RunDir;
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// `lifex diagnose`: e0.diagnose on the run's chains (every population, as bayesLife's
/// `get.countries.index` gives them), written to `diagnostics.csv` and `convergence.json`.
/// Returns whether the verdict is green.  When Raftery-Lewis cannot be computed, the files and
/// the step are written (`convergence.json` with status `error`) and an error is returned, as
/// bayesLife's `e0.diagnose` stops with one: `lifex diagnose` then exits with status 1, while
/// `lifex run` goes on, as bayesLife's automatic run does.
pub fn diagnose(dir: &Path, thin: Option<u64>, burnin: Option<u64>, fixes: &[String]) -> Res<bool> {
    crate::fixes::check_for("diagnose", fixes)?;
    let mut step = StepTimer::start("diagnose");
    let (run, mut m) = RunDir::open(dir)?;
    if m.chains.is_empty() {
        return Err("the run has no chains (did `lifex fit` finish?)".into());
    }
    let mut fx = m.settings.fixes.clone();
    for f in fixes {
        fx.set_arg(f)?;
    }
    let thin = thin.unwrap_or(m.settings.diagnose.thin);
    let burnin = burnin.unwrap_or(m.settings.diagnose.burnin);
    let d = rundata::load(&run, &m)?;
    let chains = load_chains(&run, &m, &d.full.codes)?;
    let refs: Vec<&lifex_core::mcmc::Draws> = chains.iter().collect();
    let rl = crate::diagnose::raftery(&refs, &d.full.codes, burnin, thin, fx.raftery_skip_constant);
    crate::diagnose::write(
        &run,
        &refs,
        &d.full.codes,
        m.chains[0].thin,
        burnin,
        thin,
        &rl,
    )?;
    let green = matches!(&rl, Ok(x) if x.green);
    step.note(match &rl {
        Ok(x) if x.green => format!(
            "Raftery-Lewis (thin {thin}, burn-in {burnin}): converged; {} trajectories would be used",
            x.use_nr_traj
        ),
        Ok(x) => format!(
            "Raftery-Lewis (thin {thin}, burn-in {burnin}): not converged, {} more iterations \
             needed ({} parameters)",
            x.iter_needed,
            x.not_converged.len()
        ),
        Err(e) => format!(
            "Raftery-Lewis (thin {thin}, burn-in {burnin}) failed: {e}{}",
            e.mdmx_note().map(|n| format!(" ({n})")).unwrap_or_default()
        ),
    });
    step.detail("thin", thin);
    step.detail("burnin", burnin);
    step.detail("fixes", fx.describe());
    m.steps.push(step.finish());
    run.save(&m)?;
    if let Err(e) = rl {
        use lifex_core::raftery::DiagnoseError;
        let opts = lifex_core::raftery::RafteryOptions::default();
        let why = match lifex_core::raftery::draws_available(&refs, burnin, thin, &opts) {
            _ if matches!(
                e,
                DiagnoseError::NoIterations | DiagnoseError::BurninTooLarge
            ) =>
            {
                format!(
                    " The chains have run {} iterations: give a smaller --burnin, or run them \
                     longer with `lifex continue`.",
                    m.chains[0].iter
                )
            }
            Some((n, nmin)) if n.iter().any(|&k| (k as i64) < nmin as i64) => {
                let n: Vec<String> = n.iter().map(usize::to_string).collect();
                format!(
                    " Each chain has {} draws after the burn-in ({burnin} iterations) and the \
                     thinning ({thin}), and Raftery-Lewis needs at least {nmin} per chain: lower \
                     --thin or --burnin, or run the chains longer with `lifex continue` (with \
                     bayesLife's thin 225 and burn-in 10,000, some 145,000 iterations per chain).",
                    n.join(", ")
                )
            }
            Some(_)
                if matches!(
                    e,
                    DiagnoseError::Problem | DiagnoseError::DifferentVariables
                ) =>
            {
                " A parameter is constant within a chain, or a population has a single parameter \
                 that is not (bayesTFR issue #15): the fix raftery_skip_constant drops the \
                 constant parameters and lists them."
                    .to_string()
            }
            _ => String::new(),
        };
        let e = e.to_string();
        let stop = if e.ends_with('.') { "" } else { "." };
        return Err(format!("e0.diagnose: {e}{stop}{why} See docs/guide.md, section 13.").into());
    }
    Ok(green)
}

/// `lifex run`.
pub fn run(settings: Settings, out: &Path, replace: bool, toml: Option<&Path>) -> Res<()> {
    let t0 = std::time::Instant::now();
    let s = settings.clone();
    let dir = crate::fit::fit(settings, out, replace, toml)?;
    if let Some(x) = &s.extra {
        crate::extra_cmd::extra(&dir, x, s.mcmc.threads)?;
    }
    if s.diagnose.run
        && let Err(e) = diagnose(&dir, None, None, &[])
    {
        // as bayesLife's auto run wraps e0.diagnose in try(), a failed diagnosis does not stop
        // the run; it is recorded in the manifest and in convergence.json
        crate::fit::warn(&format!("diagnose: {e}"));
    }
    if s.predict.run {
        crate::predict::predict(&dir, &crate::predict::PredictArgs::default())?;
    }
    eprintln!(
        "lifex: run finished in {:.1} s; results in {}",
        t0.elapsed().as_secs_f64(),
        dir.display()
    );
    Ok(())
}
