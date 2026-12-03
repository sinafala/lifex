//! The double-logistic gain function and the log-densities of bayesLife's sampler.
//!
//! A country's expected annual gain in female e0 at level `l` is (Raftery, Chunn, Gerland and
//! Sevcikova 2013, eq. 2, in bayesLife's parametrisation)
//!
//! ```text
//! g(l) = k / (1 + exp(-A1 (l - m1) / D2)) + (z - k) / (1 + exp(-A2 (l - m2) / D4)),
//! m1 = D1 + D2 / 2,   m2 = D1 + D2 + D3 + D4 / 2,   A_j = log(p_j^2)  (p1 = p2 = 9),
//! ```
//!
//! with parameters `(D1, D2, D3, D4, k, z)`, and the gain is `g(l) + eps`,
//! `eps ~ N(0, (omega s(l))^2)`.  Two implementations of a country's log-density are provided:
//!
//! * the **exact kernel** follows bayesLife's C code (`doDL`, `dologdensityTrianglekz`) operation
//!   by operation, for tests and replay;
//! * the **fast kernel** computes the same quantity on the log scale and reuses the logistic
//!   terms that a one-parameter update does not change.  It agrees with the exact kernel to
//!   rounding (tested to 1e-10 relative).

use crate::nmath::{M_LN_SQRT_2PI, dnorm, pnorm};

/// The parameters `(D1, D2, D3, D4, k, z)` of one country, in bayesLife's order.
pub type DlPars = [f64; 6];

/// A country's data as bayesLife's sampler uses it (`get.DLdata.for.estimation`): the observed
/// annual gains `dct`, the levels `e0` they start from, and the spread `loess = s(e0)`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CountryData {
    /// The year of each gain's starting level.
    pub years: Vec<i32>,
    pub e0: Vec<f64>,
    pub dct: Vec<f64>,
    pub loess: Vec<f64>,
}

impl CountryData {
    pub fn len(&self) -> usize {
        self.dct.len()
    }
    pub fn is_empty(&self) -> bool {
        self.dct.is_empty()
    }
}

/// The double-logistic at one level, in C `doDL`'s operation order.
#[inline]
pub fn g_dl(x: &DlPars, l: f64, p1: f64, p2: f64) -> f64 {
    let (d1, d2, d3, d4, k1, z) = (x[0], x[1], x[2], x[3], x[4], x[5]);
    let m1 = d1 + 0.5 * d2;
    let m2 = d1 + d2 + d3 + 0.5 * d4;
    let k2 = z - k1;
    k1 / (1.0 + (-(p1.powf(2.0)).ln() * (l - m1) / d2).exp())
        + k2 / (1.0 + (-(p2.powf(2.0)).ln() * (l - m2) / d4).exp())
}

/// `g.dl6(x, l, p1, p2)`: the double-logistic at each level.
pub fn g_dl6(x: &DlPars, levels: &[f64], p1: f64, p2: f64) -> Vec<f64> {
    levels.iter().map(|&l| g_dl(x, l, p1, p2)).collect()
}

/// bayesLife's truncated-normal density (C `dnormtrunc` and R `dnorm.trunc`): 0 outside
/// `[low, high]`.
#[inline]
pub fn dnorm_trunc(x: f64, mean: f64, sd: f64, low: f64, high: f64) -> f64 {
    if x < low || x > high {
        return 0.0;
    }
    dnorm(x, mean, sd) / (pnorm(high, mean, sd) - pnorm(low, mean, sd))
}

/// bayesLife's `par.integral`: the probability that a normal variable with mean `par` and
/// precision `sigma_inv^2` lies in `[low, up]`.
#[inline]
pub fn par_integral(par: f64, sigma_inv: f64, low: f64, up: f64) -> f64 {
    pnorm((up - par) * sigma_inv, 0.0, 1.0) - pnorm((low - par) * sigma_inv, 0.0, 1.0)
}

/// R's `pmax(v, .Machine$double.xmin)`, which keeps NaN.
#[inline]
pub fn pmax_xmin(v: f64) -> f64 {
    if v.is_nan() || v >= f64::MIN_POSITIVE {
        v
    } else {
        f64::MIN_POSITIVE
    }
}

/// A country's log-density in bayesLife's C order (`dologdensityTrianglekz`).
///
/// `par_idx` is 0-based (bayesLife's is 1-based); `x` replaces `dlpars[par_idx]`.  The data
/// term floors each year's density at 1e-100, as bayesLife does.  `omega` multiplies the spread
/// before the call, as `logdensity.Triangle.k.z.c` does.
#[allow(clippy::too_many_arguments)]
pub fn logdens_country_exact(
    x: f64,
    mean: f64,
    sd: f64,
    low: f64,
    up: f64,
    par_idx: usize,
    dlpars: &DlPars,
    p1: f64,
    p2: f64,
    omega: f64,
    data: &CountryData,
) -> f64 {
    let mut pars = *dlpars;
    pars[par_idx] = x;
    let mut s = 0.0;
    for t in 0..data.len() {
        let dl = g_dl(&pars, data.e0[t], p1, p2);
        let mut dens = dnorm(data.dct[t], dl, omega * data.loess[t]);
        if dens < 1e-100 {
            dens = 1e-100;
        }
        s += dens.ln();
    }
    s + dnorm_trunc(x, mean, sd, low, up).ln()
}

/// The world-level log-density of one hyper-mean (bayesLife's `logdensity.Triangle.k.z`): a
/// truncated-normal prior on `[low, up]` times the truncated-normal densities of the countries'
/// values `par_c` around it, each floored at the smallest positive double.
#[allow(clippy::too_many_arguments)]
pub fn logdens_world_mean(
    par: f64,
    low: f64,
    up: f64,
    alpha: f64,
    delta: f64,
    par_c: &[f64],
    sd: f64,
    c_low: f64,
    c_up: f64,
) -> f64 {
    let prior = pmax_xmin(dnorm_trunc(par, alpha, delta, low, up)).ln();
    prior + sum_log_dnorm_trunc(par_c, par, sd, c_low, c_up)
}

/// The world-level log-density of a precision (bayesLife's `logdensity.lambda`): a
/// Gamma(nu / 2, rate tau^2) prior times the countries' truncated-normal densities with standard
/// deviation `1 / sqrt(lambda)`.
pub fn logdens_lambda(
    lambda: f64,
    nu: f64,
    c_low: f64,
    c_up: f64,
    mean: f64,
    par_c: &[f64],
    tau_sq: f64,
) -> f64 {
    let prior = crate::nmath::dgamma(lambda, nu / 2.0, tau_sq).ln();
    prior + sum_log_dnorm_trunc(par_c, mean, 1.0 / lambda.sqrt(), c_low, c_up)
}

/// `sum(log(pmax(dnorm.trunc(x, mean, sd, low, high), xmin)))`.
fn sum_log_dnorm_trunc(x: &[f64], mean: f64, sd: f64, low: f64, high: f64) -> f64 {
    // the truncation constant is the same for every element
    let z = pnorm(high, mean, sd) - pnorm(low, mean, sd);
    let mut s = 0.0;
    for &v in x {
        let d = if v < low || v > high {
            0.0
        } else {
            dnorm(v, mean, sd) / z
        };
        s += pmax_xmin(d).ln();
    }
    s
}

/// The sum of squares in omega's full conditional for one country,
/// `sum(((dct - g.dl6(pars, e0))^2) / loess^2)`.
pub fn omega_sum_of_squares(pars: &DlPars, data: &CountryData, p1: f64, p2: f64) -> f64 {
    let mut s = 0.0;
    for t in 0..data.len() {
        let r = data.dct[t] - g_dl(pars, data.e0[t], p1, p2);
        s += (r * r) / (data.loess[t] * data.loess[t]);
    }
    s
}

/// `log(1e-100)`: the floor of one year's log-density.
#[inline]
pub fn ln_floor() -> f64 {
    (1e-100_f64).ln()
}

/// Workspace for the fast kernel of one country: the terms that depend on omega (fixed within a
/// sweep) and the cached logistic terms of the current one-parameter update.
#[derive(Clone, Debug, Default)]
pub struct FastWork {
    /// 0.5 / (omega s_t)^2
    half_iv: Vec<f64>,
    /// log(omega s_t) + log(sqrt(2 pi))
    lc: Vec<f64>,
    /// a term of g that the current update does not change
    fixed: Vec<f64>,
    /// the logistic factors 1 / (1 + exp(.)) of the two terms
    q1: Vec<f64>,
    q2: Vec<f64>,
    ln_floor: f64,
}

/// What the fast kernel caches for an update of parameter `par_idx`.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Cached {
    /// nothing: D1 or D2 move both logistic terms
    Nothing,
    /// the first term: D3 or D4 move only the second
    FirstTerm,
    /// both logistic factors: k and z enter linearly
    Factors,
}

/// The fast kernel of one country's log-density, prepared for updates of one parameter.
pub struct FastKernel<'a> {
    data: &'a CountryData,
    work: &'a mut FastWork,
    pars: DlPars,
    par_idx: usize,
    a1: f64,
    a2: f64,
    cached: Cached,
}

impl FastWork {
    /// Sets the terms that depend on omega (bayesLife passes `omega * loess` as the sd).
    pub fn set_omega(&mut self, data: &CountryData, omega: f64) {
        let n = data.len();
        self.half_iv.resize(n, 0.0);
        self.lc.resize(n, 0.0);
        self.fixed.resize(n, 0.0);
        self.q1.resize(n, 0.0);
        self.q2.resize(n, 0.0);
        for t in 0..n {
            let sd = omega * data.loess[t];
            self.half_iv[t] = 0.5 / (sd * sd);
            self.lc[t] = sd.ln() + M_LN_SQRT_2PI;
        }
        self.ln_floor = ln_floor();
    }
}

impl<'a> FastKernel<'a> {
    /// Prepares the kernel for updates of `pars[par_idx]` (0-based), the others held at `pars`.
    pub fn new(
        data: &'a CountryData,
        work: &'a mut FastWork,
        pars: &DlPars,
        par_idx: usize,
        p1: f64,
        p2: f64,
    ) -> Self {
        let a1 = -(p1.powf(2.0)).ln();
        let a2 = -(p2.powf(2.0)).ln();
        let cached = match par_idx {
            0 | 1 => Cached::Nothing,
            2 | 3 => Cached::FirstTerm,
            _ => Cached::Factors,
        };
        let (d1, d2, d3, d4, k, _) = (pars[0], pars[1], pars[2], pars[3], pars[4], pars[5]);
        let m1 = d1 + 0.5 * d2;
        let m2 = d1 + d2 + d3 + 0.5 * d4;
        match cached {
            Cached::Nothing => {}
            Cached::FirstTerm => {
                for t in 0..data.len() {
                    work.fixed[t] = k / (1.0 + (a1 * (data.e0[t] - m1) / d2).exp());
                }
            }
            Cached::Factors => {
                for t in 0..data.len() {
                    work.q1[t] = 1.0 / (1.0 + (a1 * (data.e0[t] - m1) / d2).exp());
                    work.q2[t] = 1.0 / (1.0 + (a2 * (data.e0[t] - m2) / d4).exp());
                }
            }
        }
        FastKernel {
            data,
            work,
            pars: *pars,
            par_idx,
            a1,
            a2,
            cached,
        }
    }

    /// The data term of the log-density with `pars[par_idx] = x`.
    pub fn loglik(&self, x: f64) -> f64 {
        let mut p = self.pars;
        p[self.par_idx] = x;
        let (d1, d2, d3, d4, k, z) = (p[0], p[1], p[2], p[3], p[4], p[5]);
        let d = self.data;
        let w = &*self.work;
        let n = d.len();
        let mut s = 0.0;
        match self.cached {
            Cached::Nothing => {
                let m1 = d1 + 0.5 * d2;
                let m2 = d1 + d2 + d3 + 0.5 * d4;
                let k2 = z - k;
                for t in 0..n {
                    let l = d.e0[t];
                    let g = k / (1.0 + (self.a1 * (l - m1) / d2).exp())
                        + k2 / (1.0 + (self.a2 * (l - m2) / d4).exp());
                    let r = d.dct[t] - g;
                    s += (-(r * r) * w.half_iv[t] - w.lc[t]).max(w.ln_floor);
                }
            }
            Cached::FirstTerm => {
                let m2 = d1 + d2 + d3 + 0.5 * d4;
                let k2 = z - k;
                for t in 0..n {
                    let g = w.fixed[t] + k2 / (1.0 + (self.a2 * (d.e0[t] - m2) / d4).exp());
                    let r = d.dct[t] - g;
                    s += (-(r * r) * w.half_iv[t] - w.lc[t]).max(w.ln_floor);
                }
            }
            Cached::Factors => {
                let k2 = z - k;
                for t in 0..n {
                    let g = k * w.q1[t] + k2 * w.q2[t];
                    let r = d.dct[t] - g;
                    s += (-(r * r) * w.half_iv[t] - w.lc[t]).max(w.ln_floor);
                }
            }
        }
        s
    }
}
