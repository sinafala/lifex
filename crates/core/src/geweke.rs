//! Geweke's (2004) joint-distribution test of the whole sweep.
//!
//! Two simulators of the joint distribution of parameters and data must agree:
//!
//! * the **marginal-conditional** simulator draws the parameters from the prior and the data
//!   from the model, independently each time;
//! * the **successive-conditional** simulator alternates one sweep of the sampler (parameters
//!   given data) with a fresh draw of the data given the parameters.
//!
//! If the sweep leaves the posterior invariant, both give draws from the same joint
//! distribution, so the moments of the parameters agree (and equal the prior's).
//!
//! The prior below is the one bayesLife's sampler implies, written down from the model and not
//! from the sampler's code: world D_i ~ N(a_i, delta_i) on the prior bounds (and the sum limits),
//! k and z ~ N(a, delta) on their bounds, lambda ~ Gamma(nu / 2, rate tau^2), omega ~ U(0, 10)
//! (the Gibbs step's conditional is that of a uniform prior), and each country's D_i ~
//! N(D_i, 1 / lambda_i), k ~ N(k, 1 / lambda_k), z ~ N(z, 1 / lambda_z) on the country bounds
//! (and the sum limits).  The data are the annual gains, N(g(e0), (omega s(e0))^2) at fixed
//! levels.
//!
//! **The sum limits.** bayesLife's world-level steps normalise the countries' truncated normals
//! over their bounds alone, while the country steps also impose the sum limits on D1..D4.  These
//! conditionals belong to the joint distribution in which the countries' sum limit is an
//! unnormalised indicator: the prior of the world parameters is the stated one times K^C, where K
//! is the probability that a country's D1..D4, drawn within their bounds, sum to within the
//! limits.  [`PriorMode::Joint`] samples that joint by rejecting whole draws (the world and all
//! countries together); [`PriorMode::PerCountry`] redraws each country until its sum is within
//! the limits, which is the joint with the stated world prior.  The two agree when the limits do
//! not bind.

use crate::dl::FastWork;
use crate::dl::{CountryData, g_dl};
use crate::mcmc::{ChainRng, Kernel, Model, State, SweepConfig, World, sweep};
use crate::options::Options;
use crate::rng::{Slot, Stream, stream};
use crate::samplers::{Events, SamplerError, rgamma, rnorm, runif};
use crate::spread;

/// The design of a Geweke run.
#[derive(Clone, Debug)]
pub struct GewekeConfig {
    pub n_countries: usize,
    pub n_years: usize,
    /// Draws of each simulator.
    pub n_draws: usize,
    pub seed: u64,
    pub kernel: Kernel,
    /// Options; `Options::annual()` with wide sum limits for the exactness test.
    pub opts: Options,
    /// Batches for the successive-conditional simulator's Monte Carlo error.
    pub n_batches: usize,
    pub prior_mode: PriorMode,
}

/// How the prior simulator imposes the countries' sum limits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PriorMode {
    /// Reject the whole draw (world and countries) if any country's sum is outside the limits:
    /// the joint distribution that bayesLife's sampler targets.
    Joint,
    /// Redraw each country until its sum is within the limits: the stated hierarchical prior.
    PerCountry,
}

impl GewekeConfig {
    /// The exactness test's design: bayesLife's annual options with sum limits [0, 400], which
    /// never bind under the prior's bounds.
    pub fn exactness(n_draws: usize, seed: u64) -> Self {
        let mut opts = Options::annual();
        opts.sum_triangle_lim = [0.0, 400.0];
        GewekeConfig {
            n_countries: 4,
            n_years: 6,
            n_draws,
            seed,
            kernel: Kernel::Fast,
            opts,
            n_batches: 100,
            prior_mode: PriorMode::Joint,
        }
    }
}

/// One statistic: the mean of a function of the parameters under both simulators.
#[derive(Clone, Debug)]
pub struct GewekeStat {
    pub name: String,
    pub mean_mc: f64,
    pub se_mc: f64,
    pub mean_sc: f64,
    pub se_sc: f64,
    pub z: f64,
}

/// The result of a Geweke run.
#[derive(Clone, Debug)]
pub struct GewekeResult {
    pub stats: Vec<GewekeStat>,
    pub events: Events,
    /// Times the prior's sum limits rejected a draw (marginal-conditional simulator).
    pub prior_sum_rejections: u64,
    pub seconds: f64,
}

impl GewekeResult {
    pub fn max_abs_z(&self) -> f64 {
        self.stats.iter().map(|s| s.z.abs()).fold(0.0, f64::max)
    }
}

/// The fixed levels and spreads of the synthetic data (gains are redrawn).
fn design(cfg: &GewekeConfig) -> Vec<CountryData> {
    (0..cfg.n_countries)
        .map(|c| {
            let mut d = CountryData::default();
            for t in 0..cfg.n_years {
                let e0 = 30.0 + 55.0 * (t as f64 + 0.5 * (c % 2) as f64) / cfg.n_years as f64;
                d.years.push(t as i32);
                d.e0.push(e0);
                d.dct.push(0.0);
                d.loess.push(spread::lookup(e0).expect("in the table"));
            }
            d
        })
        .collect()
}

/// A normal draw truncated to [a, b], by rejection (exact).
fn rtn(rng: &mut Stream, mean: f64, sd: f64, a: f64, b: f64) -> f64 {
    for _ in 0..100_000_000u64 {
        let v = rnorm(rng, mean, sd);
        if v >= a && v <= b {
            return v;
        }
    }
    panic!("truncated normal: no draw in [{a}, {b}] (mean {mean}, sd {sd})");
}

/// A draw of all parameters from the prior (see [`PriorMode`]).
pub fn sample_prior(
    opts: &Options,
    n_countries: usize,
    mode: PriorMode,
    rng: &mut Stream,
    rejections: &mut u64,
) -> State {
    loop {
        if let Some(s) = try_prior(opts, n_countries, mode, rng, rejections) {
            return s;
        }
        *rejections += 1;
    }
}

/// One attempt; `None` when [`PriorMode::Joint`] rejects the draw.
fn try_prior(
    opts: &Options,
    n_countries: usize,
    mode: PriorMode,
    rng: &mut Stream,
    rejections: &mut u64,
) -> Option<State> {
    let lim = opts.sum_triangle_lim;
    let triangle = loop {
        let t: [f64; 4] = std::array::from_fn(|i| {
            rtn(
                rng,
                opts.a[i],
                opts.delta[i],
                opts.triangle.prior_low[i],
                opts.triangle.prior_up[i],
            )
        });
        let s: f64 = t.iter().sum();
        if s >= lim[0] && s <= lim[1] {
            break t;
        }
        *rejections += 1;
    };
    let k = rtn(
        rng,
        opts.a[4],
        opts.delta[4],
        opts.k.prior_low,
        opts.k.prior_up,
    );
    let z = rtn(
        rng,
        opts.a[5],
        opts.delta[5],
        opts.z.prior_low,
        opts.z.prior_up,
    );
    let gamma = |rng: &mut Stream, i: usize| -> f64 {
        rgamma(rng, opts.nu / 2.0, opts.tau[i] * opts.tau[i]).expect("valid gamma")
    };
    let lambda: [f64; 4] = std::array::from_fn(|i| gamma(rng, i));
    let lambda_k = gamma(rng, 4);
    let lambda_z = gamma(rng, 5);
    let omega = runif(rng, 0.0, 10.0);
    let world = World {
        triangle,
        k,
        z,
        lambda,
        lambda_k,
        lambda_z,
        omega,
    };
    let b = opts.country_bounds();
    let mut countries = Vec::with_capacity(n_countries);
    for _ in 0..n_countries {
        let t = loop {
            let t: [f64; 4] = std::array::from_fn(|i| {
                rtn(rng, triangle[i], 1.0 / lambda[i].sqrt(), b.low[i], b.up[i])
            });
            let s: f64 = t.iter().sum();
            if s >= lim[0] && s <= lim[1] {
                break t;
            }
            if mode == PriorMode::Joint {
                return None;
            }
            *rejections += 1;
        };
        let kc = rtn(rng, k, 1.0 / lambda_k.sqrt(), b.low[4], b.up[4]);
        let zc = rtn(rng, z, 1.0 / lambda_z.sqrt(), b.low[5], b.up[5]);
        countries.push([t[0], t[1], t[2], t[3], kc, zc]);
    }
    Some(State { world, countries })
}

/// Draws the gains given the parameters.
pub fn simulate_gains(data: &mut [CountryData], state: &State, opts: &Options, rng: &mut Stream) {
    for (c, d) in data.iter_mut().enumerate() {
        let th = &state.countries[c];
        for t in 0..d.len() {
            let sd = state.world.omega * d.loess[t];
            d.dct[t] = g_dl(th, d.e0[t], opts.dl_p1, opts.dl_p2) + rnorm(rng, 0.0, sd);
        }
    }
}

/// The functions whose means are compared: each world parameter and its square, and the
/// average over countries of each country parameter and of its square.
fn functions(state: &State) -> Vec<f64> {
    let w = state.world.to_array();
    let mut v = Vec::with_capacity(38);
    for x in w {
        v.push(x);
    }
    for x in w {
        v.push(x * x);
    }
    let c = state.countries.len() as f64;
    for i in 0..6 {
        v.push(state.countries.iter().map(|p| p[i]).sum::<f64>() / c);
    }
    for i in 0..6 {
        v.push(state.countries.iter().map(|p| p[i] * p[i]).sum::<f64>() / c);
    }
    v
}

fn function_names() -> Vec<String> {
    let w = crate::mcmc::WORLD_NAMES;
    let c = crate::mcmc::COUNTRY_NAMES;
    w.iter()
        .map(|n| n.to_string())
        .chain(w.iter().map(|n| format!("{n}^2")))
        .chain(c.iter().map(|n| format!("mean {n}")))
        .chain(c.iter().map(|n| format!("mean {n}^2")))
        .collect()
}

/// Runs both simulators and compares the means.
pub fn run(cfg: &GewekeConfig) -> Result<GewekeResult, SamplerError> {
    let t0 = std::time::Instant::now();
    let names = function_names();
    let nf = names.len();
    let mut prior_rej = 0u64;

    // marginal-conditional: independent prior draws
    let mut r_mc = stream(cfg.seed, 0, Slot::Init);
    let mut sum_mc = vec![0.0; nf];
    let mut sq_mc = vec![0.0; nf];
    for _ in 0..cfg.n_draws {
        let s = sample_prior(
            &cfg.opts,
            cfg.n_countries,
            cfg.prior_mode,
            &mut r_mc,
            &mut prior_rej,
        );
        for (j, v) in functions(&s).into_iter().enumerate() {
            sum_mc[j] += v;
            sq_mc[j] += v * v;
        }
    }

    // successive-conditional: a sweep, then new gains
    let mut data = design(cfg);
    let mut r_data = stream(cfg.seed, 1, Slot::Init);
    let mut r_start = stream(cfg.seed, 2, Slot::Init);
    let mut state = sample_prior(
        &cfg.opts,
        cfg.n_countries,
        cfg.prior_mode,
        &mut r_start,
        &mut prior_rej,
    );
    simulate_gains(&mut data, &state, &cfg.opts, &mut r_data);
    let mut model = Model::from_data(data, &cfg.opts);
    let mut rng = ChainRng::new(cfg.seed, 1, cfg.n_countries);
    let mut work = vec![FastWork::default(); cfg.n_countries];
    let sweep_cfg = SweepConfig {
        kernel: cfg.kernel,
        parallel: false,
    };
    let mut events = Events::default();
    let batch = cfg.n_draws / cfg.n_batches;
    let mut batch_means = vec![vec![0.0; cfg.n_batches]; nf];
    let mut sum_sc = vec![0.0; nf];
    for m in 0..batch * cfg.n_batches {
        sweep(
            &model,
            &mut state,
            &mut rng,
            &mut work,
            sweep_cfg,
            &mut events,
        )?;
        simulate_gains(&mut model.data, &state, &cfg.opts, &mut r_data);
        let b = m / batch;
        for (j, v) in functions(&state).into_iter().enumerate() {
            batch_means[j][b] += v / batch as f64;
            sum_sc[j] += v;
        }
    }
    let n_sc = (batch * cfg.n_batches) as f64;
    let n_mc = cfg.n_draws as f64;
    let stats = (0..nf)
        .map(|j| {
            let mean_mc = sum_mc[j] / n_mc;
            let var_mc = (sq_mc[j] / n_mc - mean_mc * mean_mc) * n_mc / (n_mc - 1.0);
            let se_mc = (var_mc / n_mc).sqrt();
            let mean_sc = sum_sc[j] / n_sc;
            let bm = &batch_means[j];
            let nb = bm.len() as f64;
            let var_b = bm
                .iter()
                .map(|x| (x - mean_sc) * (x - mean_sc))
                .sum::<f64>()
                / (nb - 1.0);
            let se_sc = (var_b / nb).sqrt();
            GewekeStat {
                name: names[j].clone(),
                mean_mc,
                se_mc,
                mean_sc,
                se_sc,
                z: (mean_mc - mean_sc) / (se_mc * se_mc + se_sc * se_sc).sqrt(),
            }
        })
        .collect();
    Ok(GewekeResult {
        stats,
        events,
        prior_sum_rejections: prior_rej,
        seconds: t0.elapsed().as_secs_f64(),
    })
}
