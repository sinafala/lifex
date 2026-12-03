//! The samplers of bayesLife's MCMC: its slice sampler (Neal's stepping out and shrinkage, as in
//! bayesLife's `slice.sampling`), and the truncated normal and gamma draws of `rnorm.trunc` and
//! `rgamma.ltrunc`, with their rules when a draw keeps falling outside the bounds.
//!
//! Every draw goes through [`RandomSource`], which lifex's ChaCha20 streams and R's own generators
//! ([`crate::rrng::RRng`], for the replay mode) both implement.  The wrappers follow R's C
//! functions (`runif`, `rnorm`, `rexp`, `rgamma`), including when they draw nothing.

use crate::rng::Stream;
use crate::rrng::RRng;
use rand_distr::{Distribution, Exp1, Gamma, Open01, StandardNormal};
use thiserror::Error;

/// A source of the basic random draws.
pub trait RandomSource {
    /// Whether the wrappers fuse `a + b * u` into one multiply-add, as R's C code compiled by
    /// clang does on Apple Silicon (true for R's generators, so that the replay matches R).
    const FUSED: bool = false;
    /// A uniform draw on (0, 1) (R's `unif_rand()`).
    fn unif(&mut self) -> f64;
    /// A standard exponential draw (R's `exp_rand()`).
    fn exp1(&mut self) -> f64;
    /// A standard normal draw (R's `norm_rand()`).
    fn std_normal(&mut self) -> f64;
    /// A gamma draw with this shape and scale (R's C `rgamma(a, scale)`); NaN if invalid.
    fn gamma_scale(&mut self, shape: f64, scale: f64) -> f64;
    /// A uniform integer in 0..n (R's `R_unif_index`, behind `sample()`).
    fn unif_index(&mut self, n: usize) -> usize {
        ((n as f64) * self.unif()).floor() as usize
    }
}

impl RandomSource for Stream {
    fn unif(&mut self) -> f64 {
        Open01.sample(self)
    }
    fn exp1(&mut self) -> f64 {
        Exp1.sample(self)
    }
    fn std_normal(&mut self) -> f64 {
        StandardNormal.sample(self)
    }
    fn gamma_scale(&mut self, shape: f64, scale: f64) -> f64 {
        match Gamma::new(shape, scale) {
            Ok(g) => g.sample(self),
            Err(_) => f64::NAN,
        }
    }
}

impl RandomSource for RRng {
    const FUSED: bool = true;
    fn unif(&mut self) -> f64 {
        self.unif_rand()
    }
    fn exp1(&mut self) -> f64 {
        self.exp_rand()
    }
    fn std_normal(&mut self) -> f64 {
        self.norm_rand()
    }
    fn gamma_scale(&mut self, shape: f64, scale: f64) -> f64 {
        self.rgamma(shape, scale)
    }
    fn unif_index(&mut self, n: usize) -> usize {
        self.r_unif_index(n as f64) as usize
    }
}

#[derive(Debug, Error, Clone, PartialEq)]
pub enum SamplerError {
    /// bayesLife's `stop('Problem in slice sampling')`: no point of the interval was accepted
    /// within `maxit` shrinkage steps.
    #[error("problem in slice sampling: no point accepted in {maxit} steps (x0 = {x0})")]
    SliceNoAccept { x0: f64, maxit: usize },
    /// A log-density was NaN where R would stop with "missing value where TRUE/FALSE needed".
    #[error("the log-density is NaN at {at} (x0 = {x0})")]
    NanDensity { x0: f64, at: f64 },
    #[error("invalid gamma parameters: shape {shape}, rate {rate}")]
    Gamma { shape: f64, rate: f64 },
}

/// Counts of events that R reports as warnings, so that none passes unnoticed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Events {
    /// `rnorm.trunc` reached its 10 tries (R warns "Maximum iterations reached").
    pub rnorm_trunc_maxit: u64,
    /// `rgamma.ltrunc` reached its 10 tries.
    pub rgamma_ltrunc_maxit: u64,
    /// A world Delta sweep was repeated because the sum fell outside its bounds.
    pub world_delta_retries: u64,
    /// A country Delta sweep was repeated because the sum fell outside its bounds.
    pub country_delta_retries: u64,
    /// A Delta sweep failed 50 times (bayesLife then keeps the last proposals).
    pub delta_sweeps_exhausted: u64,
}

impl Events {
    pub fn add(&mut self, o: &Events) {
        self.rnorm_trunc_maxit += o.rnorm_trunc_maxit;
        self.rgamma_ltrunc_maxit += o.rgamma_ltrunc_maxit;
        self.world_delta_retries += o.world_delta_retries;
        self.country_delta_retries += o.country_delta_retries;
        self.delta_sweeps_exhausted += o.delta_sweeps_exhausted;
    }
}

/// A uniform draw on (0, 1), as R's `unif_rand()`.
#[inline]
pub fn unif<S: RandomSource + ?Sized>(rng: &mut S) -> f64 {
    rng.unif()
}

/// R's `runif(1, a, b)`: `a` (without a draw) if `a == b`, else `a + (b - a) u`.
#[inline]
pub fn runif<S: RandomSource + ?Sized>(rng: &mut S, a: f64, b: f64) -> f64 {
    if a == b {
        return a;
    }
    let u = rng.unif();
    if S::FUSED {
        (b - a).mul_add(u, a)
    } else {
        a + (b - a) * u
    }
}

/// R's `rexp(1)`: `1 * exp_rand()`.
#[inline]
pub fn rexp<S: RandomSource + ?Sized>(rng: &mut S) -> f64 {
    rng.exp1()
}

/// R's `rnorm(1, mean, sd)`: `mean` (without a draw) if `sd == 0` or `mean` is not finite.
#[inline]
pub fn rnorm<S: RandomSource + ?Sized>(rng: &mut S, mean: f64, sd: f64) -> f64 {
    if sd == 0.0 || !mean.is_finite() {
        return mean;
    }
    let z = rng.std_normal();
    if S::FUSED {
        sd.mul_add(z, mean)
    } else {
        mean + sd * z
    }
}

/// R's `rgamma(1, shape, rate = rate)`, which passes `scale = 1 / rate` to C.
pub fn rgamma<S: RandomSource + ?Sized>(
    rng: &mut S,
    shape: f64,
    rate: f64,
) -> Result<f64, SamplerError> {
    if !(shape > 0.0 && rate > 0.0 && shape.is_finite() && rate.is_finite()) {
        return Err(SamplerError::Gamma { shape, rate });
    }
    let v = rng.gamma_scale(shape, 1.0 / rate);
    if v.is_nan() {
        return Err(SamplerError::Gamma { shape, rate });
    }
    Ok(v)
}

/// R's `rt(1, df)`: a normal draw divided by `sqrt(rchisq(df) / df)`, the chi-squared draw being
/// `rgamma(df / 2, scale = 2)`; a normal draw when `df` is infinite.
pub fn rt<S: RandomSource + ?Sized>(rng: &mut S, df: f64) -> f64 {
    if df.is_nan() || df <= 0.0 {
        return f64::NAN;
    }
    if !df.is_finite() {
        return rng.std_normal();
    }
    let num = rng.std_normal();
    num / (rng.gamma_scale(df / 2.0, 2.0) / df).sqrt()
}

/// bayesLife's `slice.sampling(x0, fun, width, low, up, maxit = 50)`, a slightly modified version
/// of Radford Neal's R code (17 March 2008): one update of `x0` for the log-density `logf`
/// restricted to `[low, up]`.
///
/// The initial interval of length `width` is placed at random around `x0`, stepped out at most
/// `maxit - 1` times in all (split at random between the two ends) while its ends lie inside
/// `[low, up]` and inside the slice, clipped to `[low, up]`, and then shrunk towards `x0` until a
/// point inside the slice is drawn.  Returns `x0` if the clipped interval is empty.
pub fn slice_sample<S, F>(
    rng: &mut S,
    x0: f64,
    mut logf: F,
    width: f64,
    low: f64,
    up: f64,
    maxit: usize,
) -> Result<f64, SamplerError>
where
    S: RandomSource + ?Sized,
    F: FnMut(f64) -> f64,
{
    let gx0 = logf(x0);
    let z = gx0 - rexp(rng);
    if z.is_nan() {
        return Err(SamplerError::NanDensity { x0, at: x0 });
    }
    let mut l = x0 - runif(rng, 0.0, width);
    let mut r = l + width;
    let mut j = runif(rng, 0.0, maxit as f64).floor() as i64;
    let mut k = (maxit as i64 - 1) - j;
    // R evaluates `fun(L) > z` only when the earlier conditions hold (`&&`)
    let above = |v: f64, at: f64| -> Result<bool, SamplerError> {
        if v.is_nan() {
            Err(SamplerError::NanDensity { x0, at })
        } else {
            Ok(v > z)
        }
    };
    while j > 0 && l > low && above(logf(l), l)? {
        l -= width;
        j -= 1;
    }
    while k > 0 && r < up && above(logf(r), r)? {
        r += width;
        k -= 1;
    }
    if l < low {
        l = low;
    }
    if r > up {
        r = up;
    }
    if l > r {
        return Ok(x0);
    }
    for _ in 0..maxit {
        let x1 = runif(rng, l, r);
        let v = logf(x1);
        if v.is_nan() {
            return Err(SamplerError::NanDensity { x0, at: x1 });
        }
        if z <= v {
            return Ok(x1);
        }
        if x1 < x0 {
            l = x1;
        } else {
            r = x1;
        }
    }
    Err(SamplerError::SliceNoAccept { x0, maxit })
}

/// bayesLife's `rnorm.trunc(mean, sd, low, high)`: normal draws until one lies in `[low, high]`,
/// at most 10.
///
/// This keeps bayesLife's rule exactly, including its edge: the counter is tested after the
/// loop, so when the 10th draw is the first inside the bounds, R still replaces it by `high`
/// (and warns).  Each replacement is counted in `events`.
pub fn rnorm_trunc<S: RandomSource + ?Sized>(
    rng: &mut S,
    mean: f64,
    sd: f64,
    low: f64,
    high: f64,
    events: &mut Events,
) -> f64 {
    const MAXIT: usize = 10;
    let mut temp = -999.0;
    let mut i = 1;
    while (temp < low || temp > high) && i <= MAXIT {
        temp = rnorm(rng, mean, sd);
        i += 1;
    }
    if i > MAXIT {
        temp = if temp < low { low } else { high };
        events.rnorm_trunc_maxit += 1;
    }
    temp
}

/// bayesLife's `rgamma.ltrunc(shape, rate, low)`: gamma draws until one is at least `low`, at
/// most 10, with the same edge as [`rnorm_trunc`] (after 10 draws the value is `low`).
pub fn rgamma_ltrunc<S: RandomSource + ?Sized>(
    rng: &mut S,
    shape: f64,
    rate: f64,
    low: f64,
    events: &mut Events,
) -> Result<f64, SamplerError> {
    const MAXIT: usize = 10;
    let mut temp = -999.0;
    let mut i = 1;
    while temp < low && i <= MAXIT {
        temp = rgamma(rng, shape, rate)?;
        i += 1;
    }
    if i > MAXIT {
        temp = low;
        events.rgamma_ltrunc_maxit += 1;
    }
    Ok(temp)
}
