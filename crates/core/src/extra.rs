//! bayesLife's `run.e0.mcmc.extra`: populations added after the world fit (MDMx's parts of an
//! aggregate that is itself in the run) are sampled given the world posterior, without changing
//! it (`e0.mcmc.ini.extra`, `e0.mcmc.sampling.extra`).
//!
//! In every iteration the world parameters are those of a stored draw picked at random, and each
//! added population's parameters get one update as in the world fit.  bayesLife picks the draws
//! of every chain from chain 1's draws only (bayesLife issue #12,
//! <https://github.com/PPgp/bayesLife/issues/12>): that is lifex's default, and
//! [`ExtraOptions::from_all_chains`] picks them from every chain instead.

use crate::dl::{DlPars, FastWork};
use crate::mcmc::{Kernel, Model, World, update_country};
use crate::samplers::{Events, RandomSource, SamplerError, rnorm};

#[derive(Clone, Copy, Debug, Default)]
pub struct ExtraOptions {
    /// bayesLife samples every chain's world draws from chain 1's (issue #12); true samples from
    /// all chains' draws.
    pub from_all_chains: bool,
    pub kernel: Kernel,
}

/// The populations `run.e0.mcmc.extra` processes, as indices of a run prepared with
/// [`crate::data::prepare_with_extra`]: the prediction-only ones already in the run (processed
/// again), then the appended ones; `n_main` is the number of countries of the world fit's run.
pub fn extra_indices(n_estimation: usize, n_main: usize, n_all: usize) -> (Vec<usize>, Vec<usize>) {
    ((n_estimation..n_main).collect(), (n_main..n_all).collect())
}

/// `e0.mcmc.ini.extra`: starting values from the parameters' starting normal distributions,
/// clamped to bounds (without the scaling of the D's that the world fit's starting values get),
/// first for the populations processed again (D1 for each, then D2, ..., k, z), then for the
/// appended ones.  Returns them in the order `replace` then `new`.
///
/// bayesLife clamps the populations processed again to the options' bounds
/// ([`crate::options::Options::country_bounds`]) and the appended ones to their own
/// (`meta$country.bounds`); they differ only with `country.overwrites`, and then a starting value
/// can lie outside the population's own bounds, from where its first update moves it inside.
pub fn initial_extra<S: RandomSource + ?Sized>(
    model: &Model,
    replace: &[usize],
    new: &[usize],
    rng: &mut S,
) -> Vec<DlPars> {
    let o = &model.opts;
    let options_bounds = o.country_bounds();
    let mut out = Vec::with_capacity(replace.len() + new.len());
    for (set, own) in [(replace, false), (new, true)] {
        let bounds = |c: usize| if own { model.bounds[c] } else { options_bounds };
        let mut p = vec![[0.0; 6]; set.len()];
        for i in 0..4 {
            for (k, &c) in set.iter().enumerate() {
                let b = &bounds(c);
                p[k][i] = rnorm(rng, o.triangle_c.ini_mean[i], o.triangle_c.ini_sd[i])
                    .max(b.low[i])
                    .min(b.up[i]);
            }
        }
        for (k, &c) in set.iter().enumerate() {
            let b = &bounds(c);
            p[k][4] = rnorm(rng, o.k_c.ini_mean[0], o.k_c.ini_sd[0])
                .max(b.low[4])
                .min(b.up[4]);
        }
        for (k, &c) in set.iter().enumerate() {
            let b = &bounds(c);
            p[k][5] = rnorm(rng, o.z_c.ini_mean[0], o.z_c.ini_sd[0])
                .max(b.low[5])
                .min(b.up[5]);
        }
        out.extend(p);
    }
    out
}

/// `e0.mcmc.sampling.extra` for one chain: `niter` iterations, each with the world parameters of
/// a draw picked from `posterior` (`sample(posterior.sample, niter, replace = TRUE)`, drawn
/// first) and one update of every added population.  `world_pool` holds the stored world draws
/// after burn-in of every chain, chain 1's first; the draws are picked among its first
/// `pick_from` rows.  Returns the added populations' parameters after every iteration.
#[allow(clippy::too_many_arguments)]
pub fn sample_extra_chain<S: RandomSource + ?Sized>(
    model: &Model,
    extra: &[usize],
    world_pool: &[World],
    pick_from: usize,
    niter: usize,
    init: &[DlPars],
    kernel: Kernel,
    rng: &mut S,
    events: &mut Events,
) -> Result<Vec<Vec<DlPars>>, SamplerError> {
    let picks: Vec<usize> = (0..niter).map(|_| rng.unif_index(pick_from)).collect();
    let worlds: Vec<World> = picks.iter().map(|&i| world_pool[i]).collect();
    update_extra(model, extra, &worlds, init, kernel, rng, events)
}

/// The updates of `e0.mcmc.sampling.extra` given each iteration's world parameters (`worlds`,
/// one per iteration, drawn from the posterior by the caller): one update of every added
/// population per iteration, from `init`.  Returns the added populations' parameters after every
/// iteration.  lifexR calls it on worlds that bayesLife's own R code picked.
pub fn update_extra<S: RandomSource + ?Sized>(
    model: &Model,
    extra: &[usize],
    worlds: &[World],
    init: &[DlPars],
    kernel: Kernel,
    rng: &mut S,
    events: &mut Events,
) -> Result<Vec<Vec<DlPars>>, SamplerError> {
    let mut pars = init.to_vec();
    let mut work = vec![FastWork::default(); extra.len()];
    let mut out = Vec::with_capacity(worlds.len());
    for world in worlds {
        for (k, &c) in extra.iter().enumerate() {
            update_country(
                &mut pars[k],
                world,
                &model.opts,
                &model.bounds[c],
                &model.data[c],
                rng,
                &mut work[k],
                kernel,
                events,
            )?;
        }
        out.push(pars.clone());
    }
    Ok(out)
}
