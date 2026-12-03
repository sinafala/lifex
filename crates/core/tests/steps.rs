//! Each sampler step on a target whose answer is known (scoping plan, section 6.2).
//!
//! A valid MCMC step leaves its target distribution unchanged: started from an exact draw of the
//! target, its output is again an exact draw.  Each test draws `N` independent exact inputs
//! (from the known distribution, or by inverting a fine quadrature of the conditional density,
//! which the test writes down independently of the engine), applies the engine's step once to
//! each, and compares the outputs with the target by a Kolmogorov-Smirnov test.

use lifex_core::dl::{CountryData, FastWork, g_dl};
use lifex_core::mcmc::{
    Kernel, Model, State, World, country_coordinate, prepare_country_work, step_lambda,
    step_lambda_k, step_lambda_z, step_omega, step_world_k, step_world_z,
    world_triangle_coordinate,
};
use lifex_core::nmath::{dnorm, pnorm};
use lifex_core::options::Options;
use lifex_core::rng::{Slot, Stream, stream};
use lifex_core::samplers::{Events, rgamma, rgamma_ltrunc, rnorm, rnorm_trunc, slice_sample, unif};
use lifex_core::spread;

const N: usize = 40_000;
/// A step fails if the KS test rejects at this level (the seeds are fixed, so the tests are
/// deterministic).
const P_MIN: f64 = 1e-3;

/// The Kolmogorov-Smirnov statistic and its asymptotic p-value (Stephens' correction).
fn ks(mut xs: Vec<f64>, cdf: impl Fn(f64) -> f64) -> (f64, f64) {
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = xs.len() as f64;
    let mut d: f64 = 0.0;
    for (i, &x) in xs.iter().enumerate() {
        let f = cdf(x);
        d = d.max(f - i as f64 / n).max((i + 1) as f64 / n - f);
    }
    let sn = n.sqrt();
    let lam = (sn + 0.12 + 0.11 / sn) * d;
    let mut p = 0.0;
    for k in 1..200 {
        let kf = k as f64;
        let term = 2.0 * (-1f64).powi(k - 1) * (-2.0 * kf * kf * lam * lam).exp();
        p += term;
        if term.abs() < 1e-16 {
            break;
        }
    }
    (d, p.clamp(0.0, 1.0))
}

fn check(name: &str, xs: Vec<f64>, cdf: impl Fn(f64) -> f64) {
    let (d, p) = ks(xs, cdf);
    eprintln!("{name}: KS D = {d:.5}, p = {p:.3}");
    assert!(p > P_MIN, "{name}: KS rejects (D = {d}, p = {p})");
}

/// A density known up to a constant, tabulated on a fine grid: its CDF and inverse CDF.
struct Grid {
    x: Vec<f64>,
    cdf: Vec<f64>,
}

impl Grid {
    fn new(logf: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> Grid {
        let x: Vec<f64> = (0..n)
            .map(|i| a + (b - a) * i as f64 / (n - 1) as f64)
            .collect();
        let lf: Vec<f64> = x.iter().map(|&v| logf(v)).collect();
        let m = lf.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let f: Vec<f64> = lf.iter().map(|&v| (v - m).exp()).collect();
        let mut cdf = vec![0.0; n];
        for i in 1..n {
            cdf[i] = cdf[i - 1] + 0.5 * (f[i] + f[i - 1]) * (x[i] - x[i - 1]);
        }
        let tot = cdf[n - 1];
        cdf.iter_mut().for_each(|c| *c /= tot);
        Grid { x, cdf }
    }
    /// A grid on the part of [a, b_max] where the density is above exp(-50) of its maximum,
    /// found on a probe grid (log-spaced when the range spans many orders of magnitude).
    fn auto(logf: impl Fn(f64) -> f64 + Copy, a: f64, b_max: f64, n: usize) -> Grid {
        let m = 20_001;
        let probe: Vec<f64> = if a > 0.0 && b_max / a > 1e3 {
            let (la, lb) = (a.ln(), b_max.ln());
            (0..m)
                .map(|i| (la + (lb - la) * i as f64 / (m - 1) as f64).exp())
                .collect()
        } else {
            (0..m)
                .map(|i| a + (b_max - a) * i as f64 / (m - 1) as f64)
                .collect()
        };
        let lf: Vec<f64> = probe.iter().map(|&v| logf(v)).collect();
        let top = lf.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let last = lf.iter().rposition(|&v| v > top - 50.0).unwrap();
        let first = lf.iter().position(|&v| v > top - 50.0).unwrap();
        let lo = probe[first.saturating_sub(1)];
        let hi = probe[(last + 1).min(m - 1)];
        Grid::new(logf, lo, hi, n)
    }
    fn cdf_at(&self, v: f64) -> f64 {
        if v <= self.x[0] {
            return 0.0;
        }
        if v >= *self.x.last().unwrap() {
            return 1.0;
        }
        let j = self.x.partition_point(|&g| g < v);
        let (x0, x1) = (self.x[j - 1], self.x[j]);
        let w = (v - x0) / (x1 - x0);
        self.cdf[j - 1] + w * (self.cdf[j] - self.cdf[j - 1])
    }
    fn sample(&self, u: f64) -> f64 {
        let j = self.cdf.partition_point(|&c| c < u).max(1);
        let (c0, c1) = (self.cdf[j - 1], self.cdf[j]);
        let w = if c1 > c0 { (u - c0) / (c1 - c0) } else { 0.5 };
        self.x[j - 1] + w * (self.x[j] - self.x[j - 1])
    }
}

fn tn_cdf(x: f64, mu: f64, sd: f64, a: f64, b: f64) -> f64 {
    let (fa, fb) = (pnorm(a, mu, sd), pnorm(b, mu, sd));
    ((pnorm(x.clamp(a, b), mu, sd) - fa) / (fb - fa)).clamp(0.0, 1.0)
}

fn rng(slot: usize) -> Stream {
    stream(20261203, 0, Slot::Country(1000 + slot))
}

// ---------------------------------------------------------------------------------------------
// The sampler primitives

#[test]
fn slice_sampler_on_a_truncated_normal() {
    for (width, tag) in [(1.0, "narrow"), (10.0, "wide")] {
        let (mu, sd, a, b) = (1.0, 2.0, -1.0, 4.0);
        let mut r = rng(1);
        let logf = |x: f64| dnorm(x, mu, sd).ln();
        let mut out = Vec::with_capacity(N);
        for _ in 0..N {
            let x0 = loop {
                let v = rnorm(&mut r, mu, sd);
                if (a..=b).contains(&v) {
                    break v;
                }
            };
            out.push(slice_sample(&mut r, x0, logf, width, a, b, 50).unwrap());
        }
        check(
            &format!("slice sampler, truncated normal, {tag} width"),
            out,
            |x| tn_cdf(x, mu, sd, a, b),
        );
    }
}

#[test]
fn slice_sampler_on_a_gamma_without_upper_bound() {
    // shape 2, rate 50: a precision-like target, sampled with the lambdas' width 0.1 on (0, inf)
    let rate = 50.0;
    let mut r = rng(2);
    let logf = |x: f64| {
        if x <= 0.0 {
            f64::NEG_INFINITY
        } else {
            x.ln() - rate * x
        }
    };
    let mut out = Vec::with_capacity(N);
    for _ in 0..N {
        let x0 = rgamma(&mut r, 2.0, rate).unwrap();
        out.push(slice_sample(&mut r, x0, logf, 0.1, 0.0, f64::INFINITY, 50).unwrap());
    }
    check("slice sampler, gamma(2) on (0, inf)", out, |x| {
        let v = rate * x.max(0.0);
        1.0 - (-v).exp() * (1.0 + v)
    });
}

#[test]
fn truncated_normal_draws() {
    let (mu, sd, a, b) = (0.0, 1.0, -0.5, 1.5);
    let mut r = rng(3);
    let mut ev = Events::default();
    let out: Vec<f64> = (0..N)
        .map(|_| rnorm_trunc(&mut r, mu, sd, a, b, &mut ev))
        .collect();
    eprintln!(
        "rnorm.trunc: {} draws reached the 10 tries",
        ev.rnorm_trunc_maxit
    );
    check("rnorm.trunc", out, |x| tn_cdf(x, mu, sd, a, b));
}

#[test]
fn left_truncated_gamma_draws() {
    // shape 3, rate 2, truncated below at 1 (P(X < 1) = 0.32)
    let (rate, low) = (2.0, 1.0);
    let mut r = rng(4);
    let mut ev = Events::default();
    let out: Vec<f64> = (0..N)
        .map(|_| rgamma_ltrunc(&mut r, 3.0, rate, low, &mut ev).unwrap())
        .collect();
    let g3 = |x: f64| {
        let v = rate * x;
        1.0 - (-v).exp() * (1.0 + v + v * v / 2.0)
    };
    eprintln!(
        "rgamma.ltrunc: {} draws reached the 10 tries",
        ev.rgamma_ltrunc_maxit
    );
    check("rgamma.ltrunc", out, |x| {
        ((g3(x.max(low)) - g3(low)) / (1.0 - g3(low))).clamp(0.0, 1.0)
    });
}

#[test]
fn truncated_draws_keep_bayeslifes_rule_after_ten_tries() {
    // a normal that almost never falls in [10, 11]: after 10 tries bayesLife returns a bound
    let mut r = rng(5);
    let mut ev = Events::default();
    let v = rnorm_trunc(&mut r, 0.0, 1.0, 10.0, 11.0, &mut ev);
    assert_eq!(v, 10.0);
    assert_eq!(ev.rnorm_trunc_maxit, 1);
    let v = rgamma_ltrunc(&mut r, 1.0, 1.0, 50.0, &mut ev).unwrap();
    assert_eq!(v, 50.0);
    assert_eq!(ev.rgamma_ltrunc_maxit, 1);
}

// ---------------------------------------------------------------------------------------------
// A small synthetic model and state for the conditional steps

fn synthetic_model() -> (Model, State) {
    let opts = Options::annual();
    let mut r = rng(10);
    let truth: Vec<[f64; 6]> = (0..6)
        .map(|c| {
            let c = c as f64;
            [
                14.0 + c,
                40.0 - c,
                9.0 + 0.5 * c,
                20.0 + c,
                0.5 + 0.05 * c,
                0.11 + 0.002 * c,
            ]
        })
        .collect();
    let omega = 0.6;
    let data: Vec<CountryData> = truth
        .iter()
        .enumerate()
        .map(|(c, th)| {
            let mut d = CountryData::default();
            for t in 0..25 {
                let e0 = 35.0 + 1.6 * t as f64 + 2.0 * c as f64 + unif(&mut r);
                let s = spread::lookup(e0).unwrap();
                d.years.push(1950 + t);
                d.e0.push(e0);
                d.dct
                    .push(g_dl(th, e0, opts.dl_p1, opts.dl_p2) + rnorm(&mut r, 0.0, omega * s));
                d.loess.push(s);
            }
            d
        })
        .collect();
    let model = Model::from_data(data, &opts);
    let state = State {
        world: World {
            triangle: [15.0, 38.0, 10.0, 21.0],
            k: 0.55,
            z: 0.115,
            lambda: [0.05, 0.04, 0.03, 0.06],
            lambda_k: 8.0,
            lambda_z: 900.0,
            omega,
        },
        countries: truth,
    };
    (model, state)
}

/// The log-density of N(x; mean, sd) truncated to [a, b] (without bayesLife's floors).
fn log_tn(x: f64, mean: f64, sd: f64, a: f64, b: f64) -> f64 {
    if x < a || x > b {
        return f64::NEG_INFINITY;
    }
    dnorm(x, mean, sd).ln() - (pnorm(b, mean, sd) - pnorm(a, mean, sd)).ln()
}

// ---------------------------------------------------------------------------------------------
// The world-level steps

#[test]
fn world_delta_coordinates_keep_their_conditional() {
    let (model, state) = synthetic_model();
    let o = &model.opts;
    let lim = o.sum_triangle_lim;
    for i in 0..4 {
        let current = state.world.triangle;
        let others: f64 = (0..4).filter(|&j| j != i).map(|j| current[j]).sum();
        let a = o.triangle.prior_low[i].max(lim[0] - others);
        let b = o.triangle.prior_up[i].min(lim[1] - others);
        let sd = 1.0 / state.world.lambda[i].sqrt();
        let (cl, cu) = (o.triangle_c.prior_low[i], o.triangle_c.prior_up[i]);
        let logf = |x: f64| {
            log_tn(x, o.a[i], o.delta[i], a, b)
                + state
                    .countries
                    .iter()
                    .map(|p| log_tn(p[i], x, sd, cl, cu))
                    .sum::<f64>()
        };
        let grid = Grid::new(logf, a, b, 200_001);
        let mut r = rng(20 + i);
        let mut st = state.clone();
        let mut out = Vec::with_capacity(N);
        for _ in 0..N {
            st.world.triangle[i] = grid.sample(unif(&mut r));
            out.push(world_triangle_coordinate(&model, &st, i, &current, &mut r).unwrap());
        }
        check(&format!("world D{} coordinate", i + 1), out, |x| {
            grid.cdf_at(x)
        });
    }
}

#[test]
fn world_k_metropolis_hastings_keeps_its_conditional() {
    let (model, state) = synthetic_model();
    let o = &model.opts;
    let sd = 1.0 / state.world.lambda_k.sqrt();
    let (cl, cu) = (o.k_c.prior_low[0], o.k_c.prior_up[0]);
    let logf = |x: f64| {
        log_tn(x, o.a[4], o.delta[4], o.k.prior_low, o.k.prior_up)
            + state
                .countries
                .iter()
                .map(|p| log_tn(p[4], x, sd, cl, cu))
                .sum::<f64>()
    };
    let grid = Grid::new(logf, o.k.prior_low, o.k.prior_up, 200_001);
    let mut r = rng(30);
    let mut st = state.clone();
    let mut ev = Events::default();
    let mut out = Vec::with_capacity(N);
    let mut moved = 0;
    for _ in 0..N {
        let x0 = grid.sample(unif(&mut r));
        st.world.k = x0;
        step_world_k(&model, &mut st, &mut r, &mut ev).unwrap();
        moved += (st.world.k != x0) as usize;
        out.push(st.world.k);
    }
    eprintln!("world k: accepted {:.1} %", 100.0 * moved as f64 / N as f64);
    check("world k (Metropolis-Hastings)", out, |x| grid.cdf_at(x));
}

#[test]
fn world_z_keeps_its_conditional() {
    let (model, state) = synthetic_model();
    let o = &model.opts;
    let sd = 1.0 / state.world.lambda_z.sqrt();
    let (cl, cu) = (o.z_c.prior_low[0], o.z_c.prior_up[0]);
    let logf = |x: f64| {
        log_tn(x, o.a[5], o.delta[5], o.z.prior_low, o.z.prior_up)
            + state
                .countries
                .iter()
                .map(|p| log_tn(p[5], x, sd, cl, cu))
                .sum::<f64>()
    };
    let grid = Grid::new(logf, o.z.prior_low, o.z.prior_up, 200_001);
    let mut r = rng(31);
    let mut st = state.clone();
    let mut out = Vec::with_capacity(N);
    for _ in 0..N {
        st.world.z = grid.sample(unif(&mut r));
        step_world_z(&model, &mut st, &mut r).unwrap();
        out.push(st.world.z);
    }
    check("world z", out, |x| grid.cdf_at(x));
}

// ---------------------------------------------------------------------------------------------
// The countries

fn country_logpost(
    model: &Model,
    state: &State,
    c: usize,
    i: usize,
    x: f64,
    dlx: &[f64; 6],
) -> f64 {
    let o = &model.opts;
    let w = &state.world;
    let d = &model.data[c];
    let mut th = *dlx;
    th[i] = x;
    let mut s = 0.0;
    for t in 0..d.len() {
        s += dnorm(
            d.dct[t],
            g_dl(&th, d.e0[t], o.dl_p1, o.dl_p2),
            w.omega * d.loess[t],
        )
        .ln();
    }
    s
}

#[test]
fn country_coordinates_keep_their_conditional() {
    let (model, state) = synthetic_model();
    let o = &model.opts;
    let lim = o.sum_triangle_lim;
    let w = state.world;
    let c = 2;
    let dlx = state.countries[c];
    let b = &model.bounds[c];
    let cases: Vec<(usize, Kernel)> = (0..6)
        .map(|i| (i, Kernel::Fast))
        .chain([(0, Kernel::Exact), (3, Kernel::Exact), (4, Kernel::Exact)])
        .collect();
    for (i, kernel) in cases {
        let (mean, sd, a, bb) = if i < 4 {
            let others: f64 = (0..4).filter(|&j| j != i).map(|j| dlx[j]).sum();
            (
                w.triangle[i],
                1.0 / w.lambda[i].sqrt(),
                b.low[i].max(lim[0] - others),
                b.up[i].min(lim[1] - others),
            )
        } else if i == 4 {
            (w.k, 1.0 / w.lambda_k.sqrt(), b.low[4], b.up[4])
        } else {
            (w.z, 1.0 / w.lambda_z.sqrt(), b.low[5], b.up[5])
        };
        let logf =
            |x: f64| country_logpost(&model, &state, c, i, x, &dlx) + log_tn(x, mean, sd, a, bb);
        let grid = Grid::auto(logf, a, bb, 200_001);
        let mut r = rng(40 + i);
        let mut work = FastWork::default();
        prepare_country_work(&mut work, &model.data[c], w.omega, kernel);
        let mut out = Vec::with_capacity(N);
        for _ in 0..N {
            let x0 = grid.sample(unif(&mut r));
            let mut d = dlx;
            d[i] = x0;
            let x1 = country_coordinate(
                i,
                x0,
                &d,
                &w,
                o,
                b,
                &model.data[c],
                &mut r,
                &mut work,
                kernel,
            )
            .unwrap();
            out.push(x1);
        }
        check(
            &format!(
                "country {} coordinate, {kernel:?} kernel",
                lifex_core::mcmc::COUNTRY_NAMES[i]
            ),
            out,
            |x| grid.cdf_at(x),
        );
    }
}

// ---------------------------------------------------------------------------------------------
// omega and the precisions

#[test]
fn omega_gibbs_draw_is_its_conditional() {
    // omega's conditional under a uniform prior on (0, 10]:
    // p(omega) ~ omega^-N exp(-SS / (2 omega^2)), with N gains and SS their scaled sum of squares
    let (model, state) = synthetic_model();
    let o = &model.opts;
    let n_obs: usize = model.data.iter().map(|d| d.len()).sum();
    let ss: f64 = (0..model.n_countries())
        .map(|c| {
            lifex_core::dl::omega_sum_of_squares(
                &state.countries[c],
                &model.data[c],
                o.dl_p1,
                o.dl_p2,
            )
        })
        .sum();
    let logf = |w: f64| {
        if w <= 0.0 || w > 10.0 {
            f64::NEG_INFINITY
        } else {
            -(n_obs as f64) * w.ln() - ss / (2.0 * w * w)
        }
    };
    let grid = Grid::auto(logf, 1e-6, 10.0, 200_001);
    let mut r = rng(50);
    let mut st = state.clone();
    let mut ev = Events::default();
    let out: Vec<f64> = (0..N)
        .map(|_| {
            step_omega(&model, &mut st, ss, &mut r, &mut ev).unwrap();
            st.world.omega
        })
        .collect();
    check("omega (Gibbs)", out, |x| grid.cdf_at(x));
}

fn log_gamma_prior(l: f64, nu: f64, tau_sq: f64) -> f64 {
    if l <= 0.0 {
        f64::NEG_INFINITY
    } else {
        (nu / 2.0 - 1.0) * l.ln() - tau_sq * l
    }
}

#[test]
fn lambda_steps_keep_their_conditionals() {
    let (model, state) = synthetic_model();
    let o = &model.opts;
    // lambda_1 and lambda_3 (slice), lambda_z (slice), lambda_k (Metropolis-Hastings)
    for which in ["lambda_1", "lambda_3", "lambda.z", "lambda.k"] {
        let (i, mean, cl, cu, tau) = match which {
            "lambda_1" => (
                0,
                state.world.triangle[0],
                o.triangle_c.prior_low[0],
                o.triangle_c.prior_up[0],
                o.tau[0],
            ),
            "lambda_3" => (
                2,
                state.world.triangle[2],
                o.triangle_c.prior_low[2],
                o.triangle_c.prior_up[2],
                o.tau[2],
            ),
            "lambda.k" => (
                4,
                state.world.k,
                o.k_c.prior_low[0],
                o.k_c.prior_up[0],
                o.tau[4],
            ),
            _ => (
                5,
                state.world.z,
                o.z_c.prior_low[0],
                o.z_c.prior_up[0],
                o.tau[5],
            ),
        };
        let logf = |l: f64| {
            if l <= 0.0 {
                return f64::NEG_INFINITY;
            }
            let sd = 1.0 / l.sqrt();
            log_gamma_prior(l, o.nu, tau * tau)
                + state
                    .countries
                    .iter()
                    .map(|p| log_tn(p[i], mean, sd, cl, cu))
                    .sum::<f64>()
        };
        let grid = Grid::auto(logf, 1e-9, 1e5, 200_001);
        let mut r = rng(60 + i);
        let mut st = state.clone();
        let mut out = Vec::with_capacity(N);
        for _ in 0..N {
            let x0 = grid.sample(unif(&mut r));
            match which {
                "lambda.k" => {
                    st.world.lambda_k = x0;
                    step_lambda_k(&model, &mut st, &mut r).unwrap();
                    out.push(st.world.lambda_k);
                }
                "lambda.z" => {
                    st.world.lambda_z = x0;
                    step_lambda_z(&model, &mut st, &mut r).unwrap();
                    out.push(st.world.lambda_z);
                }
                _ => {
                    st.world.lambda[i] = x0;
                    step_lambda(&model, &mut st, i, &mut r).unwrap();
                    out.push(st.world.lambda[i]);
                }
            }
        }
        check(which, out, |x| grid.cdf_at(x));
    }
}

/// The k block where bayesLife's lambda_k step sticks: 36 countries whose k are spread over
/// their bounds and a small lambda_k, so that the countries' truncation constants (to the power
/// -36) dominate the conditionals of k and lambda_k.  Both steps must still keep them.
#[test]
fn k_block_steps_in_the_sticky_region_with_36_countries() {
    let (base, state0) = synthetic_model();
    let o = &base.opts;
    let mut r = rng(70);
    // 36 countries; only their k matter for these two conditionals
    let data: Vec<CountryData> = (0..36)
        .map(|c| base.data[c % base.n_countries()].clone())
        .collect();
    let model = Model::from_data(data, o);
    let mut state = state0.clone();
    state.countries = (0..36)
        .map(|c| {
            let mut p = state0.countries[c % state0.countries.len()];
            p[4] = 0.05 + 1.9 * unif(&mut r);
            p
        })
        .collect();
    state.world.k = 0.6;
    state.world.lambda_k = 0.32;
    let (cl, cu) = (o.k_c.prior_low[0], o.k_c.prior_up[0]);

    // lambda_k given k and the countries' k
    let k = state.world.k;
    let tau = o.tau[4];
    let logf = |l: f64| {
        if l <= 0.0 {
            return f64::NEG_INFINITY;
        }
        let sd = 1.0 / l.sqrt();
        log_gamma_prior(l, o.nu, tau * tau)
            + state
                .countries
                .iter()
                .map(|p| log_tn(p[4], k, sd, cl, cu))
                .sum::<f64>()
    };
    let grid = Grid::auto(logf, 1e-9, 1e4, 200_001);
    let mut st = state.clone();
    let mut moved = 0;
    let mut out = Vec::with_capacity(N);
    for _ in 0..N {
        let x0 = grid.sample(unif(&mut r));
        st.world.lambda_k = x0;
        step_lambda_k(&model, &mut st, &mut r).unwrap();
        moved += (st.world.lambda_k != x0) as usize;
        out.push(st.world.lambda_k);
    }
    eprintln!(
        "lambda.k, 36 countries: accepted {:.2} %",
        100.0 * moved as f64 / N as f64
    );
    check("lambda.k, 36 countries, sticky region", out, |x| {
        grid.cdf_at(x)
    });

    // k given lambda_k and the countries' k
    let sd = 1.0 / state.world.lambda_k.sqrt();
    let logf = |x: f64| {
        log_tn(x, o.a[4], o.delta[4], o.k.prior_low, o.k.prior_up)
            + state
                .countries
                .iter()
                .map(|p| log_tn(p[4], x, sd, cl, cu))
                .sum::<f64>()
    };
    let grid = Grid::new(logf, o.k.prior_low, o.k.prior_up, 200_001);
    let mut st = state.clone();
    let mut ev = Events::default();
    let mut out = Vec::with_capacity(N);
    for _ in 0..N {
        st.world.k = grid.sample(unif(&mut r));
        step_world_k(&model, &mut st, &mut r, &mut ev).unwrap();
        out.push(st.world.k);
    }
    check("world k, 36 countries, sticky region", out, |x| {
        grid.cdf_at(x)
    });
}
