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
use crate::options::{CountryBounds, Options};
use crate::rng::{Slot, Stream, stream};
use crate::samplers::{
    Events, SamplerError, rgamma, rgamma_ltrunc, rnorm, rnorm_trunc, runif, slice_sample, unif,
};
use rayon::prelude::*;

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

    /// A model from country data directly (synthetic data, tests).
    pub fn from_data(data: Vec<CountryData>, opts: &Options) -> Self {
        let n_obs: usize = data.iter().map(|d| d.len()).sum();
        Model {
            bounds: vec![opts.country_bounds(); data.len()],
            data,
            opts: opts.clone(),
            psi_shape: (n_obs as f64 - 1.0) / 2.0,
        }
    }

    pub fn n_countries(&self) -> usize {
        self.data.len()
    }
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
/// ranges (their midpoints when there is one chain), the country parameters from their starting
/// normal distributions, clamped to the bounds, with each Delta vector scaled into the sum limits.
pub fn initial_state(model: &Model, seed: u64, chain: usize, nr_chains: usize) -> State {
    let o = &model.opts;
    let mut rng = stream(seed, chain, Slot::Init);
    let mut ini = |low: f64, up: f64| -> f64 {
        if nr_chains == 1 {
            (low + up) / 2.0
        } else {
            runif(&mut rng, low, up)
        }
    };
    let triangle: [f64; 4] =
        std::array::from_fn(|i| ini(o.triangle.ini_low[i], o.triangle.ini_up[i]));
    let k = ini(o.k.ini_low, o.k.ini_up);
    let z = ini(o.z.ini_low, o.z.ini_up);
    let lambda: [f64; 4] = std::array::from_fn(|i| ini(o.lambda.ini_low[i], o.lambda.ini_up[i]));
    let lambda_k = ini(o.lambda_k.ini_low, o.lambda_k.ini_up);
    let lambda_z = ini(o.lambda_z.ini_low, o.lambda_z.ini_up);
    let omega = ini(o.omega.ini_low, o.omega.ini_up);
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
            p[i] = rnorm(&mut rng, o.triangle_c.ini_mean[i], o.triangle_c.ini_sd[i])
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
        p[4] = rnorm(&mut rng, o.k_c.ini_mean[0], o.k_c.ini_sd[0])
            .max(b.low[4])
            .min(b.up[4]);
    }
    for (j, p) in countries.iter_mut().enumerate() {
        let b = &model.bounds[j];
        p[5] = rnorm(&mut rng, o.z_c.ini_mean[0], o.z_c.ini_sd[0])
            .max(b.low[5])
            .min(b.up[5]);
    }
    State { world, countries }
}

/// The values of one parameter across countries.
fn column(countries: &[DlPars], i: usize) -> Vec<f64> {
    countries.iter().map(|p| p[i]).collect()
}

/// One country's update (bayesLife's `Triangle.k.z.c.update`), followed by its term of omega's
/// sum of squares.  Uses only the country's own stream.
#[allow(clippy::too_many_arguments)]
pub fn update_country(
    pars: &mut DlPars,
    world: &World,
    opts: &Options,
    bounds: &CountryBounds,
    data: &CountryData,
    rng: &mut Stream,
    work: &mut FastWork,
    kernel: Kernel,
    events: &mut Events,
) -> Result<f64, SamplerError> {
    let (p1, p2) = (opts.dl_p1, opts.dl_p2);
    let lim = opts.sum_triangle_lim;
    let omega = world.omega;
    let sigmas: [f64; 4] = std::array::from_fn(|i| 1.0 / world.lambda[i].sqrt());
    if kernel == Kernel::Fast {
        work.set_omega(data, omega);
    }
    let original = *pars;
    let mut dlx = original;
    let mut prop = [0.0; 4];
    let mut ntries = 1;
    while ntries <= DELTA_TRIES {
        for i in 0..4 {
            let x0 = original[i];
            let others: f64 = (0..4).filter(|&j| j != i).map(|j| dlx[j]).sum();
            let low = bounds.low[i].max(lim[0] - others).min(x0);
            let up = bounds.up[i].min(lim[1] - others).max(x0);
            prop[i] = update_one(
                rng,
                x0,
                i,
                &dlx,
                world.triangle[i],
                sigmas[i],
                low,
                up,
                opts.triangle_c.slice_width[i],
                p1,
                p2,
                omega,
                data,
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
    pars[4] = update_one(
        rng,
        pars[4],
        4,
        &dlx,
        world.k,
        1.0 / world.lambda_k.sqrt(),
        bounds.low[4],
        bounds.up[4],
        opts.k_c.slice_width[0],
        p1,
        p2,
        omega,
        data,
        work,
        kernel,
    )?;
    dlx[4] = pars[4];
    pars[5] = update_one(
        rng,
        pars[5],
        5,
        &dlx,
        world.z,
        1.0 / world.lambda_z.sqrt(),
        bounds.low[5],
        bounds.up[5],
        opts.z_c.slice_width[0],
        p1,
        p2,
        omega,
        data,
        work,
        kernel,
    )?;
    Ok(dl::omega_sum_of_squares(pars, data, p1, p2))
}

/// One slice update of a country parameter, with the chosen kernel.
#[allow(clippy::too_many_arguments)]
fn update_one(
    rng: &mut Stream,
    x0: f64,
    par_idx: usize,
    dlx: &DlPars,
    mean: f64,
    sd: f64,
    low: f64,
    up: f64,
    width: f64,
    p1: f64,
    p2: f64,
    omega: f64,
    data: &CountryData,
    work: &mut FastWork,
    kernel: Kernel,
) -> Result<f64, SamplerError> {
    match kernel {
        Kernel::Exact => {
            let f = |x: f64| {
                logdens_country_exact(x, mean, sd, low, up, par_idx, dlx, p1, p2, omega, data)
            };
            slice_sample(rng, x0, f, width, low, up, SLICE_MAXIT)
        }
        Kernel::Fast => {
            // the truncation constant of the prior is the same for every point of this update
            let zc = pnorm(up, mean, sd) - pnorm(low, mean, sd);
            let fk = FastKernel::new(data, work, dlx, par_idx, p1, p2);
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

/// Settings of a sweep that are not part of the model.
#[derive(Clone, Copy, Debug, Default)]
pub struct SweepConfig {
    pub kernel: Kernel,
    /// Update the countries in parallel threads (rayon).  The result does not depend on it.
    pub parallel: bool,
}

/// One iteration of bayesLife's sampler (`update.mcmc.parameters`).
pub fn sweep(
    model: &Model,
    state: &mut State,
    rng: &mut ChainRng,
    work: &mut [FastWork],
    cfg: SweepConfig,
    events: &mut Events,
) -> Result<(), SamplerError> {
    let o = &model.opts;
    let c = model.n_countries();
    let cf = c as f64;
    let w = &mut state.world;
    let wr = &mut rng.world;

    // the conjugate normal mean and sd of world k, given the countries' k (the proposal)
    let sum_k: f64 = state.countries.iter().map(|p| p[4]).sum();
    let lambda_k_sqrt = w.lambda_k.sqrt();
    let delta_sq5 = o.delta[4] * o.delta[4];
    let tr_var = 1.0 / (1.0 / delta_sq5 + cf * w.lambda_k);
    let tr_sd = tr_var.sqrt();
    let tr_mean = (o.a[4] / delta_sq5 + sum_k * w.lambda_k) * tr_var;
    let k_mass = |k: f64, s: f64| par_integral(k, s, o.k_c.prior_low[0], o.k_c.prior_up[0]);
    // bayesLife caches par.integral(k, sqrt(lambda_k))^-C; recomputing it gives the same value
    let wpar5 = k_mass(w.k, lambda_k_sqrt).powf(-cf);

    // 1. world Delta
    let lim = o.sum_triangle_lim;
    let mut current = w.triangle;
    let mut prop = [0.0; 4];
    let mut ntries = 1;
    while ntries <= DELTA_TRIES {
        for i in 0..4 {
            let others: f64 = (0..4).filter(|&j| j != i).map(|j| current[j]).sum();
            let low = o.triangle.prior_low[i].max(lim[0] - others);
            let up = o.triangle.prior_up[i].min(lim[1] - others);
            let par_c = column(&state.countries, i);
            let sd = 1.0 / w.lambda[i].sqrt();
            let (alpha, delta) = (o.a[i], o.delta[i]);
            let (c_low, c_up) = (o.triangle_c.prior_low[i], o.triangle_c.prior_up[i]);
            let f = |x: f64| logdens_world_mean(x, low, up, alpha, delta, &par_c, sd, c_low, c_up);
            prop[i] = slice_sample(
                wr,
                w.triangle[i],
                f,
                o.triangle.slice_width[i],
                low,
                up,
                SLICE_MAXIT,
            )?;
            current[i] = prop[i];
        }
        let s: f64 = prop.iter().sum();
        if s <= lim[1] && s >= lim[0] {
            break;
        }
        events.world_delta_retries += 1;
        ntries += 1;
    }
    if ntries > DELTA_TRIES {
        events.delta_sweeps_exhausted += 1;
    }
    w.triangle = prop;

    // 2. world k: independence Metropolis-Hastings
    let k_prop = rnorm_trunc(wr, tr_mean, tr_sd, o.k.prior_low, o.k.prior_up, events);
    let accept = k_mass(k_prop, lambda_k_sqrt).powf(-cf) / wpar5;
    if accept >= 1.0 || unif(wr) < accept {
        w.k = k_prop;
    }

    // 3. world z
    {
        let par_c = column(&state.countries, 5);
        let sd = 1.0 / w.lambda_z.sqrt();
        let (low, up) = (o.z.prior_low, o.z.prior_up);
        let (alpha, delta) = (o.a[5], o.delta[5]);
        let (c_low, c_up) = (o.z_c.prior_low[0], o.z_c.prior_up[0]);
        let f = |x: f64| logdens_world_mean(x, low, up, alpha, delta, &par_c, sd, c_low, c_up);
        w.z = slice_sample(wr, w.z, f, o.z.slice_width, low, up, SLICE_MAXIT)?;
    }

    // 4. the countries, each with its own stream
    let world = *w;
    let results: Vec<(Result<f64, SamplerError>, Events)> = if cfg.parallel {
        state
            .countries
            .par_iter_mut()
            .zip(rng.countries.par_iter_mut())
            .zip(work.par_iter_mut())
            .enumerate()
            .map(|(j, ((pars, r), wk))| {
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
            })
            .collect()
    } else {
        state
            .countries
            .iter_mut()
            .zip(rng.countries.iter_mut())
            .zip(work.iter_mut())
            .enumerate()
            .map(|(j, ((pars, r), wk))| {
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
            })
            .collect()
    };
    // omega's sum of squares, added in country order whatever the threads
    let mut ss = 0.0;
    for (res, ev) in results {
        ss += res?;
        events.add(&ev);
    }

    // 5. omega: Gibbs
    let w = &mut state.world;
    let prec = rgamma_ltrunc(wr, model.psi_shape, 0.5 * ss, 0.01, events)?;
    w.omega = 1.0 / prec.sqrt();

    // 6. the precisions
    let tau_sq: [f64; 6] = std::array::from_fn(|i| o.tau[i] * o.tau[i]);
    for i in 0..4 {
        let par_c = column(&state.countries, i);
        let mean = w.triangle[i];
        let (c_low, c_up) = (o.triangle_c.prior_low[i], o.triangle_c.prior_up[i]);
        let ts = tau_sq[i];
        let nu = o.nu;
        let f = |x: f64| logdens_lambda(x, nu, c_low, c_up, mean, &par_c, ts);
        w.lambda[i] = slice_sample(
            wr,
            w.lambda[i],
            f,
            o.lambda.slice_width[i],
            0.0,
            f64::INFINITY,
            SLICE_MAXIT,
        )?;
    }
    // lambda_k: the conjugate gamma proposal, accepted by the ratio of truncation constants.
    // bayesLife's cached constant is for the current k (updated above) and lambda_k.
    let wpar5 = k_mass(w.k, w.lambda_k.sqrt()).powf(-cf);
    let ss_k: f64 = state
        .countries
        .iter()
        .map(|p| (p[4] - w.k) * (p[4] - w.k))
        .sum();
    let lk_prop = rgamma(wr, (o.nu + cf) / 2.0, tau_sq[4] + 0.5 * ss_k)?;
    let accept = k_mass(w.k, lk_prop.sqrt()).powf(-cf) / wpar5;
    if accept >= 1.0 || unif(wr) < accept {
        w.lambda_k = lk_prop;
    }
    {
        let par_c = column(&state.countries, 5);
        let mean = w.z;
        let (c_low, c_up) = (o.z_c.prior_low[0], o.z_c.prior_up[0]);
        let ts = tau_sq[5];
        let nu = o.nu;
        let f = |x: f64| logdens_lambda(x, nu, c_low, c_up, mean, &par_c, ts);
        w.lambda_z = slice_sample(
            wr,
            w.lambda_z,
            f,
            o.lambda_z.slice_width,
            0.0,
            f64::INFINITY,
            SLICE_MAXIT,
        )?;
    }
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
    fn push(&mut self, iter: u64, state: &State) {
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

/// The log-density functions of the world-level conditionals, exposed for tests.
pub mod conditionals {
    pub use crate::dl::{logdens_lambda, logdens_world_mean};
}

/// bayesLife's truncated-normal density, exposed for tests.
pub fn truncated_normal_density(x: f64, mean: f64, sd: f64, low: f64, high: f64) -> f64 {
    dnorm_trunc(x, mean, sd, low, high)
}
