//! `lifex extra`: bayesLife's `run.e0.mcmc.extra`, the populations added after the world fit.
//!
//! As in bayesLife, with a file every population of it that is not in the estimation is
//! processed (those already in the run are sampled again with the file's data, the others are
//! appended), each chain's world parameters are drawn from chain 1's stored draws after burn-in
//! (bayesLife #12; the fix `extra_from_all_chains` draws them from every chain), and each chain
//! gets as many draws of the added populations as it has stored draws.

use crate::config::ExtraConfig;
use crate::fit::{StepTimer, load_chains, pool, threads, warn};
use crate::input;
use crate::rundata::{self, compose_extra};
use crate::runfolder::{RunDir, write_chain};
use lifex_core::data::DataSettings;
use lifex_core::dl::DlPars;
use lifex_core::extra::{initial_extra, sample_extra_chain};
use lifex_core::mcmc::{Draws, Model, World};
use lifex_core::options::merge_overwrites;
use lifex_core::projection::{r_seq_by, thinned_burnin};
use lifex_core::rng::{Slot, stream};
use lifex_core::samplers::Events;
use rayon::prelude::*;
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// `run.e0.mcmc.extra`'s `post.idx`: the stored draws after burn-in (`total` of them) that the
/// world parameters are picked from, 1-based; with `thin` above the chains' `mcthin`,
/// `unique(round(seq(thin, total, by = thin / mcthin)))` (from `thin`, as bayesLife writes it).
/// A `thin` above `total` stops R's `seq()`, and is refused here too.
pub fn posterior_index(total: usize, thin: u64, mcthin: u64) -> Result<Vec<usize>, String> {
    let thin = thin.max(mcthin);
    if thin > mcthin {
        if thin as usize > total {
            return Err(format!(
                "thin {thin} is larger than the {total} stored draws after burn-in (R's seq() \
                 stops here: \"wrong sign in 'by' argument\")"
            ));
        }
        let mut v: Vec<usize> = r_seq_by(thin as f64, total as f64, thin as f64 / mcthin as f64)
            .into_iter()
            .map(|x| x.round_ties_even() as usize)
            .collect();
        v.dedup();
        Ok(v)
    } else {
        Ok((1..=total).collect())
    }
}

/// `lifex extra`.  `cfg` gives the file (default: the run's female file), the codes asked for
/// (checked to be in it), the burn-in and thinning, the overwrites and the seed.
pub fn extra(dir: &Path, cfg: &ExtraConfig, threads_arg: Option<usize>) -> Res<()> {
    extra_with_fixes(dir, cfg, threads_arg, &[])
}

/// `lifex extra` with fixes for this step (`extra_from_all_chains`; the run's own fixes are in
/// force already).
pub fn extra_with_fixes(
    dir: &Path,
    cfg: &ExtraConfig,
    threads_arg: Option<usize>,
    fixes_args: &[String],
) -> Res<()> {
    crate::fixes::check_for("extra", fixes_args)?;
    let mut step = StepTimer::start("extra");
    let (run, mut m) = RunDir::open(dir)?;
    let mut fixes = m.settings.fixes.clone();
    for f in fixes_args {
        fixes.set_arg(f)?;
    }
    if m.chains.is_empty() {
        return Err("the run has no chains (did `lifex fit` finish?)".into());
    }
    if m.settings.data.supplemental.is_some() {
        return Err(lifex_core::data::DataError::SupplementalWithExtra
            .to_string()
            .into());
    }
    let k = m.extra_steps.len() + 1;
    // the step's inputs, copied into the run
    let (e0_role, format) = match &cfg.e0 {
        Some(p) => {
            let role = format!("extra{k}_e0");
            let f = input::detect(p, cfg.format)?;
            let rec = run.copy_input(&role, p)?;
            m.inputs.insert(role.clone(), rec);
            (role, f)
        }
        None => {
            let f = match m.settings.data.format {
                Some(f) => f,
                None => input::detect(&run.input(&m, "female")?, None)?,
            };
            ("female".to_string(), f)
        }
    };
    let ow_role = match &cfg.country_overwrites {
        Some(p) => {
            let role = format!("extra{k}_country_overwrites");
            let rec = run.copy_input(&role, p)?;
            m.inputs.insert(role.clone(), rec);
            Some(role)
        }
        None => None,
    };
    let data = rundata::load(&run, &m)?;
    let (table, _) = input::read_e0(&run.input(&m, &e0_role)?, Some(format))?;
    for c in &cfg.countries {
        if !table.codes.contains(c) {
            return Err(format!(
                "country {c} is not in the extra file (with a file, bayesLife processes the \
                 file's populations)"
            )
            .into());
        }
    }
    let new_ow = rundata::read_overwrites(
        match &ow_role {
            Some(r) => Some(run.input(&m, r)?),
            None => None,
        }
        .as_deref(),
    )?;
    let mut opts = data.opts_full.clone();
    opts.country_overwrites = merge_overwrites(&opts.country_overwrites, &new_ow);
    let d = &m.settings.data;
    let ds = DataSettings {
        start_year: d.start_year,
        present_year: d.present_year,
        constant_variance: d.constant_variance,
        supplemental: None,
    };
    let mut full = data.full.clone();
    let n_before = full.n_countries();
    let comp = compose_extra(&mut full, &table, &ds, &opts)?;
    if !comp.skipped.is_empty() {
        // bayesTFR's message
        step.note(format!(
            "Countries {} used for estimation and will be excluded from processing.",
            comp.skipped
                .iter()
                .map(|c| c.to_string())
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }
    let added: Vec<usize> = comp.replace.iter().chain(&comp.new).copied().collect();
    if added.is_empty() {
        step.note("Nothing to be done.");
        m.steps.push(step.finish());
        run.save(&m)?;
        return Ok(());
    }
    let seed = cfg.seed.unwrap_or(m.settings.seed() + (k as u64 - 1));
    let model = Model::new(&full, &opts);
    let old_codes = data.full.codes.clone();
    let chains = load_chains(&run, &m, &old_codes)?;
    let mcthin = m.chains[0].thin;
    let tb = thinned_burnin(mcthin, cfg.burnin);
    let total = chains[0].len().saturating_sub(tb);
    if total == 0 {
        return Err("no stored draws after burn-in in chain 1".into());
    }
    // world draws after burn-in, chain 1's first (rbind over the chains, as bayesLife builds them)
    let after: Vec<World> = chains
        .iter()
        .flat_map(|d| d.world[tb.min(d.len())..].iter().map(World::from_array))
        .collect();
    let all = fixes.extra_from_all_chains;
    let mut post = posterior_index(if all { after.len() } else { total }, cfg.thin, mcthin)?;
    if post.len() == 1 {
        // R's sample(x, n, replace = TRUE) with a single number x samples from 1:x
        post = (1..=post[0]).collect();
    }
    let world_pool: Vec<World> = post.iter().map(|&i| after[i - 1]).collect();
    let nthreads = threads(threads_arg.or(m.settings.mcmc.threads), chains.len());
    let pool = pool(nthreads)?;
    let (replace, new) = (comp.replace.clone(), comp.new.clone());
    let kernel = m.settings.mcmc.kernel.kernel();
    let samples: Vec<(Vec<Vec<DlPars>>, Events)> = pool.install(|| {
        chains
            .par_iter()
            .enumerate()
            .map(|(c, d)| -> Res<(Vec<Vec<DlPars>>, Events)> {
                let mut rng = stream(seed, c, Slot::Extra);
                let init = initial_extra(&model, &replace, &new, &mut rng);
                let mut ev = Events::default();
                let s = sample_extra_chain(
                    &model,
                    &added,
                    &world_pool,
                    world_pool.len(),
                    d.len(),
                    &init,
                    kernel,
                    &mut rng,
                    &mut ev,
                )?;
                Ok((s, ev))
            })
            .collect::<Res<_>>()
    })?;
    // the chains with every population: the old draws, those processed replaced, the new appended
    let nfull = full.n_countries();
    let codes = full.codes.clone();
    pool.install(|| {
        chains
            .par_iter()
            .zip(&samples)
            .enumerate()
            .try_for_each(|(c, (d, (s, _)))| -> Res<()> {
                let mut nd = Draws {
                    iters: d.iters.clone(),
                    world: d.world.clone(),
                    countries: Vec::with_capacity(d.len() * nfull),
                    n_countries: nfull,
                };
                for kk in 0..d.len() {
                    for j in 0..nfull {
                        let p = match added.iter().position(|&a| a == j) {
                            Some(x) => s[kk][x],
                            None => d.countries[kk * n_before + j],
                        };
                        nd.countries.push(p);
                    }
                }
                write_chain(&run.chain_dir(c), &nd, &codes, 0)
            })
    })?;
    let ev = samples.iter().fold(Events::default(), |mut a, (_, e)| {
        a.add(e);
        a
    });
    if ev.rnorm_trunc_maxit + ev.rgamma_ltrunc_maxit > 0 {
        warn("Maximum iterations reached in a truncated draw (bayesLife warns the same)");
    }
    let rec = rundata::extra_step_record(
        &e0_role, format, ow_role, cfg.burnin, cfg.thin, seed, &comp, &full,
    );
    step.note(format!(
        "{} populations processed again ({:?}) and {} added ({:?}); world draws from {} ({} \
         stored draws after burn-in); seed {seed}",
        rec.replaced.len(),
        rec.replaced,
        rec.added.len(),
        rec.added,
        if all {
            "every chain"
        } else {
            "chain 1 (bayesLife #12)"
        },
        world_pool.len()
    ));
    step.detail("seed", seed);
    step.detail("burnin", cfg.burnin);
    step.detail("thin", cfg.thin);
    step.detail("fixes", fixes.describe());
    m.extra_steps.push(rec);
    let data_after = rundata::load(&run, &m)?;
    let female_raw = input::read_e0(&run.input(&m, "female")?, m.settings.data.format)?.0;
    rundata::write_populations(&run, &data_after, &female_raw)?;
    rundata::write_prepared(&run, &data_after.full)?;
    m.steps.push(step.finish());
    run.save(&m)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::posterior_index;

    #[test]
    fn posterior_index_follows_run_e0_mcmc_extra() {
        assert_eq!(posterior_index(5, 1, 1).unwrap(), [1, 2, 3, 4, 5]);
        // thin below the chains' own: every stored draw
        assert_eq!(posterior_index(4, 5, 10).unwrap(), [1, 2, 3, 4]);
        // seq(4, 20, by = 2): from thin, not from 1
        assert_eq!(
            posterior_index(20, 4, 2).unwrap(),
            [4, 6, 8, 10, 12, 14, 16, 18, 20]
        );
        assert!(posterior_index(7, 10, 1).is_err());
    }
}
