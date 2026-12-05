//! bayesLife's MCMC for the annual e0 model: the state, one sweep (`update.mcmc.parameters`),
//! the starting values (`update.ini.values`, `e0.mcmc.ini`) and a chain (`e0.mcmc.sampling`).
//!
//! The sweep follows bayesLife 5.3-1 step by step, in its order:
//!
//! 1. the world means D1..D4 by slice sampling, each within the bounds left by the others' sum
//!    (the sweep is repeated, up to 50 times, if the sum falls outside its limits);
//! 2. the world k by an independence Metropolis-Hastings step with a truncated-normal proposal;
//! 3. the world z by slice sampling;
//! 4. each country's D1..D4, k and z by slice sampling (the countries in parallel, each with its
//!    own random stream);
//! 5. omega by a Gibbs step: 1 / omega^2 from a gamma truncated below at 0.01;
//! 6. lambda_1..lambda_4 by slice sampling, lambda_k by an independence Metropolis-Hastings step
//!    with the conjugate gamma proposal, lambda_z by slice sampling.

use crate::data::Prepared;
use crate::dl::{
    self, CountryData, DlPars, FastKernel, FastWork, dnorm_trunc, logdens_country_exact,
    logdens_lambda, logdens_world_mean, par_integral,
};
use crate::nmath::{dnorm, pnorm};
use crate::options::{CountryBounds, Options, ini_value};
use crate::rng::{Slot, Stream, stream};
use crate::rrng::RRng;
use crate::samplers::{
    Events, RandomSource, SamplerError, rgamma, rgamma_ltrunc, rnorm, rnorm_trunc, runif,
    slice_sample, unif,
};
use rayon::prelude::*;
use thiserror::Error;

/// The maximum number of steps of the slice sampler (bayesLife's `maxit = 50`).
pub const SLICE_MAXIT: usize = 50;
/// How many times a Delta sweep is repeated when the sum falls outside its limits.
pub const DELTA_TRIES: usize = 50;

/// The names of the world parameters, in the order of [`World::to_array`] (bayesLife's names).
pub const WORLD_NAMES: [&str; 13] = [
    "Triangle_1",
    "Triangle_2",
    "Triangle_3",
    "Triangle_4",
    "k",
    "z",
    "lambda_1",
    "lambda_2",
    "lambda_3",
    "lambda_4",
    "lambda.k",
    "lambda.z",
    "omega",
];

/// The names of a country's parameters, in bayesLife's order.
pub const COUNTRY_NAMES: [&str; 6] = [
    "Triangle.c_1",
    "Triangle.c_2",
    "Triangle.c_3",
    "Triangle.c_4",
    "k.c",
    "z.c",
];

/// The world-level parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct World {
    pub triangle: [f64; 4],
    pub k: f64,
    pub z: f64,
    pub lambda: [f64; 4],
    pub lambda_k: f64,
    pub lambda_z: f64,
    pub omega: f64,
}

impl World {
    pub fn to_array(&self) -> [f64; 13] {
        let t = &self.triangle;
        let l = &self.lambda;
        [
            t[0],
            t[1],
            t[2],
            t[3],
            self.k,
            self.z,
            l[0],
            l[1],
            l[2],
            l[3],
            self.lambda_k,
            self.lambda_z,
            self.omega,
        ]
    }
    pub fn from_array(a: &[f64; 13]) -> Self {
        World {
            triangle: [a[0], a[1], a[2], a[3]],
            k: a[4],
            z: a[5],
            lambda: [a[6], a[7], a[8], a[9]],
            lambda_k: a[10],
            lambda_z: a[11],
            omega: a[12],
        }
    }
}

/// A chain's state: the world parameters and each country's (D1..D4, k, z).
#[derive(Clone, Debug, PartialEq)]
pub struct State {
    pub world: World,
    pub countries: Vec<DlPars>,
}

/// Which implementation of a country's log-density the sampler uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Kernel {
    /// bayesLife's C code, operation by operation.
    Exact,
    /// The same quantity on the log scale, with cached logistic terms.
    #[default]
    Fast,
}

/// The model of one run: the prepared data and the options.
#[derive(Clone, Debug)]
pub struct Model {
    pub data: Vec<CountryData>,
    pub bounds: Vec<CountryBounds>,
    pub opts: Options,
    pub psi_shape: f64,
}

impl Model {
    pub fn new(prepared: &Prepared, opts: &Options) -> Self {
        Model {
            data: prepared.data.clone(),
            bounds: prepared.bounds.clone(),
            opts: opts.clone(),
            psi_shape: prepared.psi_shape,
        }
    }

    /// A model from country data directly (synthetic data, tests), every country with the
    /// options' bounds.
    pub fn from_data(data: Vec<CountryData>, opts: &Options) -> Self {
        let n_obs: usize = data.iter().map(|d| d.len()).sum();
        Model {
            bounds: vec![opts.country_bounds(); data.len()],
            data,
            opts: opts.clone(),
            psi_shape: (n_obs as f64 - 1.0) / 2.0,
        }
    }

    /// A model from data prepared elsewhere, as bayesLife's meta holds them: each country's
    /// gains in `get.DLdata.for.estimation`'s order (supplemental gains last), each country's
    /// bounds (`meta$country.bounds`) and the options (`meta$mcmc.options`).  Omega's shape is
    /// computed from the gains, as `get.psi.shape` does.
    pub fn from_parts(
        data: Vec<CountryData>,
        bounds: Vec<CountryBounds>,
        opts: &Options,
    ) -> Result<Self, ModelError> {
        if data.is_empty() {
            return Err(ModelError::NoCountries);
        }
        if bounds.len() != data.len() {
            return Err(ModelError::Bounds {
                countries: data.len(),
                bounds: bounds.len(),
            });
        }
        for (c, d) in data.iter().enumerate() {
            let n = d.dct.len();
            if d.e0.len() != n || d.loess.len() != n || d.years.len() != n {
                return Err(ModelError::Lengths(c));
            }
        }
        let n_obs: usize = data.iter().map(|d| d.len()).sum();
        Ok(Model {
            data,
            bounds,
            opts: opts.clone(),
            psi_shape: (n_obs as f64 - 1.0) / 2.0,
        })
    }

    pub fn n_countries(&self) -> usize {
        self.data.len()
    }
}

/// Data that [`Model::from_parts`] refuses.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum ModelError {
    #[error("no countries")]
    NoCountries,
    #[error("{countries} countries but {bounds} sets of bounds")]
    Bounds { countries: usize, bounds: usize },
    #[error("country {0} (0-based): its years, e0, gains and spreads differ in length")]
    Lengths(usize),
}

/// The random streams and workspaces of one chain.
pub struct ChainRng {
    pub world: Stream,
    pub countries: Vec<Stream>,
}

impl ChainRng {
    pub fn new(seed: u64, chain: usize, n_countries: usize) -> Self {
        ChainRng {
            world: stream(seed, chain, Slot::World),
            countries: (0..n_countries)
                .map(|c| stream(seed, chain, Slot::Country(c)))
                .collect(),
        }
    }
}

/// Scales a Delta vector into the sum limits if it lies outside them (`scale.Triangle`).
pub fn scale_triangle(t: [f64; 4], lim: [f64; 2]) -> [f64; 4] {
    let s: f64 = t.iter().sum();
    let target = if s > lim[1] {
        Some(lim[1])
    } else if s < lim[0] {
        Some(lim[0])
    } else {
        None
    };
    match target {
        Some(v) => t.map(|x| x / s * v),
        None => t,
    }
}

/// Starting values as bayesLife draws them: the world parameters uniform on their starting
/// ranges (their midpoints when there is one chain) unless the options give them, the country
/// parameters from their starting normal distributions, clamped to the bounds, with each Delta
/// vector scaled into the sum limits.
pub fn initial_state(model: &Model, seed: u64, chain: usize, nr_chains: usize) -> State {
    let mut rng = stream(seed, chain, Slot::Init);
    initial_state_for_chain(model, &mut rng, chain, nr_chains)
}

/// [`initial_state`] from a given source, in R's order of draws (D1 for every country, then D2,
/// D3, D4, k and z), so that with R's generators it gives R's starting values; the starting
/// values the options give are chain 1's.
pub fn initial_state_with<S: RandomSource + ?Sized>(
    model: &Model,
    rng: &mut S,
    nr_chains: usize,
) -> State {
    initial_state_for_chain(model, rng, 0, nr_chains)
}

/// [`initial_state_with`] for chain `chain` (0-based) of `nr_chains`: a world parameter whose
/// starting value the options give (`ini`) takes the chain's value and draws nothing, as
/// bayesLife's `update.ini.values` and `.match.length.to.nr.chains` do.
pub fn initial_state_for_chain<S: RandomSource + ?Sized>(
    model: &Model,
    rng: &mut S,
    chain: usize,
    nr_chains: usize,
) -> State {
    let o = &model.opts;
    let mut ini = |given: &Option<Vec<f64>>, low: f64, up: f64| -> f64 {
        if let Some(v) = ini_value(given, chain, nr_chains) {
            v
        } else if nr_chains == 1 {
            (low + up) / 2.0
        } else {
            runif(rng, low, up)
        }
    };
    let t = &o.triangle;
    let triangle: [f64; 4] = std::array::from_fn(|i| ini(&t.ini[i], t.ini_low[i], t.ini_up[i]));
    let k = ini(&o.k.ini, o.k.ini_low, o.k.ini_up);
    let z = ini(&o.z.ini, o.z.ini_low, o.z.ini_up);
    let l = &o.lambda;
    let lambda: [f64; 4] = std::array::from_fn(|i| ini(&l.ini[i], l.ini_low[i], l.ini_up[i]));
    let lambda_k = ini(&o.lambda_k.ini, o.lambda_k.ini_low, o.lambda_k.ini_up);
    let lambda_z = ini(&o.lambda_z.ini, o.lambda_z.ini_low, o.lambda_z.ini_up);
    let omega = ini(&o.omega.ini, o.omega.ini_low, o.omega.ini_up);
    let world = World {
        triangle: scale_triangle(triangle, o.sum_triangle_lim),
        k,
        z,
        lambda,
        lambda_k,
        lambda_z,
        omega,
    };
    let c = model.n_countries();
    let mut countries = vec![[0.0; 6]; c];
    for i in 0..4 {
        for (j, p) in countries.iter_mut().enumerate() {
            let b = &model.bounds[j];
            p[i] = rnorm(rng, o.triangle_c.ini_mean[i], o.triangle_c.ini_sd[i])
                .max(b.low[i])
                .min(b.up[i]);
        }
    }
    for p in countries.iter_mut() {
        let t = scale_triangle([p[0], p[1], p[2], p[3]], o.sum_triangle_lim);
        p[..4].copy_from_slice(&t);
    }
    for (j, p) in countries.iter_mut().enumerate() {
        let b = &model.bounds[j];
        p[4] = rnorm(rng, o.k_c.ini_mean[0], o.k_c.ini_sd[0])
            .max(b.low[4])
            .min(b.up[4]);
    }
    for (j, p) in countries.iter_mut().enumerate() {
        let b = &model.bounds[j];
        p[5] = rnorm(rng, o.z_c.ini_mean[0], o.z_c.ini_sd[0])
            .max(b.low[5])
            .min(b.up[5]);
    }
    State { world, countries }
}

/// The values of one parameter across countries.
fn column(countries: &[DlPars], i: usize) -> Vec<f64> {
    countries.iter().map(|p| p[i]).collect()
}

/// Prepares a country's workspace for this iteration's omega (the fast kernel's terms that
/// depend on it).  [`country_coordinate`] needs it.
pub fn prepare_country_work(work: &mut FastWork, data: &CountryData, omega: f64, kernel: Kernel) {
    if kernel == Kernel::Fast {
        work.set_omega(data, omega);
    }
}

/// One slice update of country parameter `i` (0-based: D1..D4, k, z), as bayesLife's
/// `Triangle.k.z.c.update` does it: from `x0`, with the other parameters at `dlx`.
///
/// For D_i the bounds are the country bounds narrowed by the sum limits given the other three
/// values in `dlx`, and widened to include `x0`; the prior is N(world D_i, 1 / lambda_i)
/// truncated to those bounds.  For k and z the bounds are the country bounds and the priors are
/// N(world k, 1 / lambda_k) and N(world z, 1 / lambda_z).
#[allow(clippy::too_many_arguments)]
pub fn country_coordinate<S: RandomSource + ?Sized>(
    i: usize,
    x0: f64,
    dlx: &DlPars,
    world: &World,
    opts: &Options,
    bounds: &CountryBounds,
    data: &CountryData,
    rng: &mut S,
    work: &mut FastWork,
    kernel: Kernel,
) -> Result<f64, SamplerError> {
    let lim = opts.sum_triangle_lim;
    let (mean, sd, low, up, width) = if i < 4 {
        let others: f64 = (0..4).filter(|&j| j != i).map(|j| dlx[j]).sum();
        (
            world.triangle[i],
            1.0 / world.lambda[i].sqrt(),
            bounds.low[i].max(lim[0] - others).min(x0),
            bounds.up[i].min(lim[1] - others).max(x0),
            opts.triangle_c.slice_width[i],
        )
    } else if i == 4 {
        (
            world.k,
            1.0 / world.lambda_k.sqrt(),
            bounds.low[4],
            bounds.up[4],
            opts.k_c.slice_width[0],
        )
    } else {
        (
            world.z,
            1.0 / world.lambda_z.sqrt(),
            bounds.low[5],
            bounds.up[5],
            opts.z_c.slice_width[0],
        )
    };
    let (p1, p2, omega) = (opts.dl_p1, opts.dl_p2, world.omega);
    match kernel {
        Kernel::Exact => {
            let f =
                |x: f64| logdens_country_exact(x, mean, sd, low, up, i, dlx, p1, p2, omega, data);
            slice_sample(rng, x0, f, width, low, up, SLICE_MAXIT)
        }
        Kernel::Fast => {
            // the truncation constant of the prior is the same for every point of this update
            let zc = pnorm(up, mean, sd) - pnorm(low, mean, sd);
            let fk = FastKernel::new(data, work, dlx, i, p1, p2);
            let f = |x: f64| {
                let prior = if x < low || x > up {
                    0.0
                } else {
                    dnorm(x, mean, sd) / zc
                };
                fk.loglik(x) + prior.ln()
            };
            slice_sample(rng, x0, f, width, low, up, SLICE_MAXIT)
        }
    }
}

/// One country's update (bayesLife's `Triangle.k.z.c.update`), followed by its term of omega's
/// sum of squares.  Uses only the country's own stream.
#[allow(clippy::too_many_arguments)]
pub fn update_country<S: RandomSource + ?Sized>(
    pars: &mut DlPars,
    world: &World,
    opts: &Options,
    bounds: &CountryBounds,
    data: &CountryData,
    rng: &mut S,
    work: &mut FastWork,
    kernel: Kernel,
    events: &mut Events,
) -> Result<f64, SamplerError> {
    let lim = opts.sum_triangle_lim;
    prepare_country_work(work, data, world.omega, kernel);
    let original = *pars;
    let mut dlx = original;
    let mut prop = [0.0; 4];
    let mut ntries = 1;
    while ntries <= DELTA_TRIES {
        for i in 0..4 {
            prop[i] = country_coordinate(
                i,
                original[i],
                &dlx,
                world,
                opts,
                bounds,
                data,
                rng,
                work,
                kernel,
            )?;
            dlx[i] = prop[i];
        }
        let s: f64 = prop.iter().sum();
        if s <= lim[1] && s >= lim[0] {
            break;
        }
        events.country_delta_retries += 1;
        // bayesLife resets dlx after a failed sweep, also after the last one
        dlx = original;
        ntries += 1;
    }
    if ntries > DELTA_TRIES {
        events.delta_sweeps_exhausted += 1;
    }
    pars[..4].copy_from_slice(&prop);
    pars[4] = country_coordinate(
        4, pars[4], &dlx, world, opts, bounds, data, rng, work, kernel,
    )?;
    dlx[4] = pars[4];
    pars[5] = country_coordinate(
        5, pars[5], &dlx, world, opts, bounds, data, rng, work, kernel,
    )?;
    Ok(dl::omega_sum_of_squares(pars, data, opts.dl_p1, opts.dl_p2))
}

/// Settings of a sweep that are not part of the model.
#[derive(Clone, Copy, Debug, Default)]
pub struct SweepConfig {
    pub kernel: Kernel,
    /// Update the countries in parallel threads (rayon).  The result does not depend on it.
    pub parallel: bool,
}

/// par.integral(k, sqrt(lambda_k))^-C: bayesLife's cached constant for the k and lambda_k steps.
fn k_mass_pow(model: &Model, k: f64, lambda_k_sqrt: f64) -> f64 {
    let o = &model.opts;
    par_integral(k, lambda_k_sqrt, o.k_c.prior_low[0], o.k_c.prior_up[0])
        .powf(-(model.n_countries() as f64))
}

/// One slice update of world D_i, with the other three at `current` (bayesLife's
/// `update.mcmc.parameters`, first block): bounds narrowed by the sum limits, a truncated-normal
/// prior on them, and the countries' D_i around it.
pub fn world_triangle_coordinate<S: RandomSource + ?Sized>(
    model: &Model,
    state: &State,
    i: usize,
    current: &[f64; 4],
    rng: &mut S,
) -> Result<f64, SamplerError> {
    let o = &model.opts;
    let lim = o.sum_triangle_lim;
    let w = &state.world;
    let others: f64 = (0..4).filter(|&j| j != i).map(|j| current[j]).sum();
    let low = o.triangle.prior_low[i].max(lim[0] - others);
    let up = o.triangle.prior_up[i].min(lim[1] - others);
    let par_c = column(&state.countries, i);
    let sd = 1.0 / w.lambda[i].sqrt();
    let (alpha, delta) = (o.a[i], o.delta[i]);
    let (c_low, c_up) = (o.triangle_c.prior_low[i], o.triangle_c.prior_up[i]);
    let f = |x: f64| logdens_world_mean(x, low, up, alpha, delta, &par_c, sd, c_low, c_up);
    slice_sample(
        rng,
        w.triangle[i],
        f,
        o.triangle.slice_width[i],
        low,
        up,
        SLICE_MAXIT,
    )
}

/// The world D1..D4, repeated up to 50 times until their sum is within the limits.
pub fn step_world_triangle<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    rng: &mut S,
    events: &mut Events,
) -> Result<(), SamplerError> {
    let lim = model.opts.sum_triangle_lim;
    let mut current = state.world.triangle;
    let mut prop = [0.0; 4];
    let mut ntries = 1;
    while ntries <= DELTA_TRIES {
        for i in 0..4 {
            prop[i] = world_triangle_coordinate(model, state, i, &current, rng)?;
            current[i] = prop[i];
        }
        let s: f64 = prop.iter().sum();
        if s <= lim[1] && s >= lim[0] {
            break;
        }
        // bayesLife keeps the failed proposals in `current` for the next try
        events.world_delta_retries += 1;
        ntries += 1;
    }
    if ntries > DELTA_TRIES {
        events.delta_sweeps_exhausted += 1;
    }
    state.world.triangle = prop;
    Ok(())
}

/// World k: an independence Metropolis-Hastings step.  The proposal is the conjugate normal
/// given the countries' k, truncated to k's prior bounds by `rnorm.trunc`; it is accepted with
/// the ratio of the countries' truncation constants, (par.integral(k') / par.integral(k))^-C.
pub fn step_world_k<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    rng: &mut S,
    events: &mut Events,
) -> Result<(), SamplerError> {
    let o = &model.opts;
    let cf = model.n_countries() as f64;
    let w = &mut state.world;
    let sum_k: f64 = state.countries.iter().map(|p| p[4]).sum();
    let delta_sq = o.delta[4] * o.delta[4];
    let tr_var = 1.0 / (1.0 / delta_sq + cf * w.lambda_k);
    let tr_sd = tr_var.sqrt();
    let tr_mean = (o.a[4] / delta_sq + sum_k * w.lambda_k) * tr_var;
    let lks = w.lambda_k.sqrt();
    let current = k_mass_pow(model, w.k, lks);
    let k_prop = rnorm_trunc(rng, tr_mean, tr_sd, o.k.prior_low, o.k.prior_up, events);
    let accept = k_mass_pow(model, k_prop, lks) / current;
    if accept >= 1.0 || unif(rng) < accept {
        w.k = k_prop;
    }
    Ok(())
}

/// World z: one slice update.
pub fn step_world_z<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    rng: &mut S,
) -> Result<(), SamplerError> {
    let o = &model.opts;
    let par_c = column(&state.countries, 5);
    let w = &mut state.world;
    let sd = 1.0 / w.lambda_z.sqrt();
    let (low, up) = (o.z.prior_low, o.z.prior_up);
    let (alpha, delta) = (o.a[5], o.delta[5]);
    let (c_low, c_up) = (o.z_c.prior_low[0], o.z_c.prior_up[0]);
    let f = |x: f64| logdens_world_mean(x, low, up, alpha, delta, &par_c, sd, c_low, c_up);
    w.z = slice_sample(rng, w.z, f, o.z.slice_width, low, up, SLICE_MAXIT)?;
    Ok(())
}

/// Every country's update, in parallel threads if asked; returns omega's sum of squares, added
/// in country order whatever the threads.
pub fn step_countries(
    model: &Model,
    state: &mut State,
    rngs: &mut [Stream],
    work: &mut [FastWork],
    cfg: SweepConfig,
    events: &mut Events,
) -> Result<f64, SamplerError> {
    let o = &model.opts;
    let world = state.world;
    let one = |j: usize, pars: &mut DlPars, r: &mut Stream, wk: &mut FastWork| {
        let mut ev = Events::default();
        let res = update_country(
            pars,
            &world,
            o,
            &model.bounds[j],
            &model.data[j],
            r,
            wk,
            cfg.kernel,
            &mut ev,
        );
        (res, ev)
    };
    let results: Vec<(Result<f64, SamplerError>, Events)> = if cfg.parallel {
        state
            .countries
            .par_iter_mut()
            .zip(rngs.par_iter_mut())
            .zip(work.par_iter_mut())
            .enumerate()
            .map(|(j, ((pars, r), wk))| one(j, pars, r, wk))
            .collect()
    } else {
        state
            .countries
            .iter_mut()
            .zip(rngs.iter_mut())
            .zip(work.iter_mut())
            .enumerate()
            .map(|(j, ((pars, r), wk))| one(j, pars, r, wk))
            .collect()
    };
    let mut ss = 0.0;
    for (res, ev) in results {
        ss += res?;
        events.add(&ev);
    }
    Ok(ss)
}

/// Omega: a Gibbs step, 1 / omega^2 ~ Gamma(psi.shape, rate ss / 2) truncated below at 0.01.
/// This is the full conditional of omega under a uniform prior on (0, 10].
pub fn step_omega<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    ss: f64,
    rng: &mut S,
    events: &mut Events,
) -> Result<(), SamplerError> {
    let prec = rgamma_ltrunc(rng, model.psi_shape, 0.5 * ss, 0.01, events)?;
    state.world.omega = 1.0 / prec.sqrt();
    Ok(())
}

/// lambda_i (i = 0..3, the precisions of the countries' D_i): one slice update on (0, inf).
pub fn step_lambda<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    i: usize,
    rng: &mut S,
) -> Result<(), SamplerError> {
    let o = &model.opts;
    let par_c = column(&state.countries, i);
    let w = &mut state.world;
    let mean = w.triangle[i];
    let (c_low, c_up) = (o.triangle_c.prior_low[i], o.triangle_c.prior_up[i]);
    let ts = o.tau[i] * o.tau[i];
    let nu = o.nu;
    let f = |x: f64| logdens_lambda(x, nu, c_low, c_up, mean, &par_c, ts);
    w.lambda[i] = slice_sample(
        rng,
        w.lambda[i],
        f,
        o.lambda.slice_width[i],
        0.0,
        f64::INFINITY,
        SLICE_MAXIT,
    )?;
    Ok(())
}

/// lambda_k: an independence Metropolis-Hastings step with the conjugate gamma proposal,
/// accepted with the ratio of the countries' truncation constants.  With many countries it is
/// rarely accepted and sticks for long stretches at small lambda_k (bayesLife issue #8,
/// <https://github.com/PPgp/bayesLife/issues/8>); lifex reproduces it.
pub fn step_lambda_k<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    rng: &mut S,
) -> Result<(), SamplerError> {
    let o = &model.opts;
    let cf = model.n_countries() as f64;
    let ts = o.tau[4] * o.tau[4];
    let w = &mut state.world;
    let current = k_mass_pow(model, w.k, w.lambda_k.sqrt());
    let ss_k: f64 = state
        .countries
        .iter()
        .map(|p| (p[4] - w.k) * (p[4] - w.k))
        .sum();
    let prop = rgamma(rng, (o.nu + cf) / 2.0, ts + 0.5 * ss_k)?;
    let accept = k_mass_pow(model, w.k, prop.sqrt()) / current;
    if accept >= 1.0 || unif(rng) < accept {
        w.lambda_k = prop;
    }
    Ok(())
}

/// lambda_z: one slice update on (0, inf).
pub fn step_lambda_z<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    rng: &mut S,
) -> Result<(), SamplerError> {
    let o = &model.opts;
    let par_c = column(&state.countries, 5);
    let w = &mut state.world;
    let mean = w.z;
    let (c_low, c_up) = (o.z_c.prior_low[0], o.z_c.prior_up[0]);
    let ts = o.tau[5] * o.tau[5];
    let nu = o.nu;
    let f = |x: f64| logdens_lambda(x, nu, c_low, c_up, mean, &par_c, ts);
    w.lambda_z = slice_sample(
        rng,
        w.lambda_z,
        f,
        o.lambda_z.slice_width,
        0.0,
        f64::INFINITY,
        SLICE_MAXIT,
    )?;
    Ok(())
}

/// One iteration of bayesLife's sampler (`update.mcmc.parameters`), its steps in bayesLife's
/// order.
pub fn sweep(
    model: &Model,
    state: &mut State,
    rng: &mut ChainRng,
    work: &mut [FastWork],
    cfg: SweepConfig,
    events: &mut Events,
) -> Result<(), SamplerError> {
    step_world_triangle(model, state, &mut rng.world, events)?;
    step_world_k(model, state, &mut rng.world, events)?;
    step_world_z(model, state, &mut rng.world)?;
    let ss = step_countries(model, state, &mut rng.countries, work, cfg, events)?;
    step_omega(model, state, ss, &mut rng.world, events)?;
    for i in 0..4 {
        step_lambda(model, state, i, &mut rng.world)?;
    }
    step_lambda_k(model, state, &mut rng.world)?;
    step_lambda_z(model, state, &mut rng.world)?;
    Ok(())
}

/// The stored draws of a chain: bayesLife stores the starting state as draw 1, then every
/// `thin`-th iteration and the last.
#[derive(Clone, Debug, Default)]
pub struct Draws {
    /// The iteration of each draw (1 = the starting state).
    pub iters: Vec<u64>,
    /// `world[d]`: the world parameters of draw `d`, in the order of [`WORLD_NAMES`].
    pub world: Vec<[f64; 13]>,
    /// `countries[d * C + c]`: country `c`'s parameters in draw `d`.
    pub countries: Vec<DlPars>,
    pub n_countries: usize,
}

impl Draws {
    pub fn push(&mut self, iter: u64, state: &State) {
        self.iters.push(iter);
        self.world.push(state.world.to_array());
        self.countries.extend_from_slice(&state.countries);
    }
    pub fn len(&self) -> usize {
        self.iters.len()
    }
    pub fn is_empty(&self) -> bool {
        self.iters.is_empty()
    }
}

/// The result of a chain.
#[derive(Clone, Debug)]
pub struct ChainOutput {
    pub draws: Draws,
    pub last: State,
    pub events: Events,
    /// Seconds spent in the sweeps.
    pub seconds: f64,
}

/// A chain that can be extended, as `continue.e0.mcmc` extends bayesLife's: its state, random
/// streams and stored draws persist between calls of [`ChainRunner::advance`].
pub struct ChainRunner {
    pub state: State,
    pub rng: ChainRng,
    pub work: Vec<FastWork>,
    pub draws: Draws,
    pub events: Events,
    /// the last finished iteration (1 = the starting state)
    pub iter: u64,
    pub thin: u64,
    pub cfg: SweepConfig,
    pub seconds: f64,
}

impl ChainRunner {
    /// A chain at its starting state (stored as draw 1, iteration 1).
    pub fn new(
        model: &Model,
        init: State,
        thin: u64,
        seed: u64,
        chain: usize,
        cfg: SweepConfig,
    ) -> Self {
        let c = model.n_countries();
        let mut draws = Draws {
            n_countries: c,
            ..Default::default()
        };
        draws.push(1, &init);
        ChainRunner {
            state: init,
            rng: ChainRng::new(seed, chain, c),
            work: vec![FastWork::default(); c],
            draws,
            events: Events::default(),
            iter: 1,
            thin,
            cfg,
            seconds: 0.0,
        }
    }

    /// A chain at `state` after `iter` finished iterations (bayesLife's `finished.iter`), with no
    /// draw stored: for a caller that has stored the earlier draws itself, as lifexR does when
    /// bayesLife's `e0.mcmc.sampling` hands it a chain to continue.
    pub fn resume(
        model: &Model,
        state: State,
        iter: u64,
        thin: u64,
        seed: u64,
        chain: usize,
        cfg: SweepConfig,
    ) -> Self {
        let c = model.n_countries();
        ChainRunner {
            state,
            rng: ChainRng::new(seed, chain, c),
            work: vec![FastWork::default(); c],
            draws: Draws {
                n_countries: c,
                ..Default::default()
            },
            events: Events::default(),
            iter,
            thin,
            cfg,
            seconds: 0.0,
        }
    }

    /// The iterations up to `end`, storing a draw where bayesLife's `store.sample.to.disk` does:
    /// at every multiple of `thin` and at `last`, the chain's final iteration.  Unlike
    /// [`ChainRunner::advance`], a call may end between stored draws, so a chain can be run in
    /// chunks that together store exactly bayesLife's draws.
    pub fn advance_to(&mut self, model: &Model, end: u64, last: u64) -> Result<(), SamplerError> {
        let t0 = std::time::Instant::now();
        for it in self.iter + 1..=end {
            sweep(
                model,
                &mut self.state,
                &mut self.rng,
                &mut self.work,
                self.cfg,
                &mut self.events,
            )?;
            self.iter = it;
            if it % self.thin == 0 || it == last {
                self.draws.push(it, &self.state);
            }
        }
        self.seconds += t0.elapsed().as_secs_f64();
        Ok(())
    }

    /// The draws stored since the last call, leaving none.
    pub fn take_draws(&mut self) -> Draws {
        std::mem::replace(
            &mut self.draws,
            Draws {
                n_countries: self.state.countries.len(),
                ..Default::default()
            },
        )
    }

    /// `n` more iterations, storing every `thin`-th and the last of this call.
    pub fn advance(&mut self, model: &Model, n: u64) -> Result<(), SamplerError> {
        let t0 = std::time::Instant::now();
        let end = self.iter + n;
        for it in self.iter + 1..=end {
            sweep(
                model,
                &mut self.state,
                &mut self.rng,
                &mut self.work,
                self.cfg,
                &mut self.events,
            )?;
            if it % self.thin == 0 || it == end {
                self.draws.push(it, &self.state);
            }
        }
        self.iter = end;
        self.seconds += t0.elapsed().as_secs_f64();
        Ok(())
    }
}

/// Runs a chain from `init` for iterations 2..=`niter` (bayesLife counts the starting state as
/// iteration 1), storing every `thin`-th iteration and the last.
pub fn run_chain(
    model: &Model,
    init: State,
    niter: u64,
    thin: u64,
    seed: u64,
    chain: usize,
    cfg: SweepConfig,
) -> Result<ChainOutput, SamplerError> {
    let c = model.n_countries();
    let mut rng = ChainRng::new(seed, chain, c);
    let mut work = vec![FastWork::default(); c];
    let mut state = init;
    let mut draws = Draws {
        n_countries: c,
        ..Default::default()
    };
    draws.push(1, &state);
    let mut events = Events::default();
    let t0 = std::time::Instant::now();
    for iter in 2..=niter {
        sweep(model, &mut state, &mut rng, &mut work, cfg, &mut events)?;
        if iter % thin == 0 || iter == niter {
            draws.push(iter, &state);
        }
    }
    Ok(ChainOutput {
        draws,
        last: state,
        events,
        seconds: t0.elapsed().as_secs_f64(),
    })
}

/// One iteration with a single random source for every step, the countries updated in order:
/// the order of draws of R bayesLife's sequential sampler.
pub fn sweep_shared<S: RandomSource + ?Sized>(
    model: &Model,
    state: &mut State,
    rng: &mut S,
    work: &mut [FastWork],
    kernel: Kernel,
    events: &mut Events,
) -> Result<(), SamplerError> {
    step_world_triangle(model, state, rng, events)?;
    step_world_k(model, state, rng, events)?;
    step_world_z(model, state, rng)?;
    let world = state.world;
    let mut ss = 0.0;
    for (j, pars) in state.countries.iter_mut().enumerate() {
        ss += update_country(
            pars,
            &world,
            &model.opts,
            &model.bounds[j],
            &model.data[j],
            rng,
            &mut work[j],
            kernel,
            events,
        )?;
    }
    step_omega(model, state, ss, rng, events)?;
    for i in 0..4 {
        step_lambda(model, state, i, rng)?;
    }
    step_lambda_k(model, state, rng)?;
    step_lambda_z(model, state, rng)?;
    Ok(())
}

/// The replay mode (scoping plan, section 6.4): one chain with R's generators seeded as
/// `set.seed(seed)`, starting values drawn as R draws them for a single chain (the world
/// parameters at the midpoints of their starting ranges, the countries' from R's normals), and
/// R's order of draws.  With the exact kernel it reproduces
/// `run.e0.mcmc(nr.chains = 1, parallel = FALSE, seed = seed)` draw by draw, until a rounding
/// difference changes one comparison.
///
/// `ini_lambda_k`, if given, replaces lambda_k's starting value, as
/// `mcmc.options = list(lambda.k = list(ini = ...))` does in R (it draws nothing).
pub fn run_chain_replay(
    model: &Model,
    seed: i32,
    niter: u64,
    thin: u64,
    kernel: Kernel,
    ini_lambda_k: Option<f64>,
) -> Result<ChainOutput, SamplerError> {
    let mut rng = RRng::set_seed(seed);
    let mut init = initial_state_with(model, &mut rng, 1);
    if let Some(v) = ini_lambda_k {
        init.world.lambda_k = v;
    }
    let c = model.n_countries();
    let mut work = vec![FastWork::default(); c];
    let mut state = init;
    let mut draws = Draws {
        n_countries: c,
        ..Default::default()
    };
    draws.push(1, &state);
    let mut events = Events::default();
    let t0 = std::time::Instant::now();
    for iter in 2..=niter {
        sweep_shared(model, &mut state, &mut rng, &mut work, kernel, &mut events)?;
        if iter % thin == 0 || iter == niter {
            draws.push(iter, &state);
        }
    }
    Ok(ChainOutput {
        draws,
        last: state,
        events,
        seconds: t0.elapsed().as_secs_f64(),
    })
}

/// The log-density functions of the world-level conditionals, exposed for tests.
pub mod conditionals {
    pub use crate::dl::{logdens_lambda, logdens_world_mean};
}

/// bayesLife's truncated-normal density, exposed for tests.
pub fn truncated_normal_density(x: f64, mean: f64, sd: f64, low: f64, high: f64) -> f64 {
    dnorm_trunc(x, mean, sd, low, high)
}
