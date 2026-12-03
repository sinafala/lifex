//! The samplers of bayesLife's MCMC: its slice sampler (Neal's stepping out and shrinkage, as in
//! bayesLife's `slice.sampling`), and the truncated normal and gamma draws of `rnorm.trunc` and
//! `rgamma.ltrunc`, with their rules when a draw keeps falling outside the bounds.

use rand::Rng;
use rand_distr::{Distribution, Exp1, Gamma, Open01, StandardNormal};
use thiserror::Error;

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

/// A uniform draw on the open interval (0, 1), as R's `unif_rand()`.
#[inline]
pub fn unif<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    Open01.sample(rng)
}

/// R's `runif(1, a, b)`: `a` if `a == b`, else `a + (b - a) u`.
#[inline]
pub fn runif<R: Rng + ?Sized>(rng: &mut R, a: f64, b: f64) -> f64 {
    if a == b { a } else { a + (b - a) * unif(rng) }
}

/// A standard exponential draw (R's `rexp(1)`).
#[inline]
pub fn rexp<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    Exp1.sample(rng)
}

/// A normal draw (R's `rnorm(1, mean, sd)`).
#[inline]
pub fn rnorm<R: Rng + ?Sized>(rng: &mut R, mean: f64, sd: f64) -> f64 {
    let z: f64 = StandardNormal.sample(rng);
    mean + sd * z
}

/// A gamma draw with shape and rate (R's `rgamma(1, shape, rate = rate)`).
pub fn rgamma<R: Rng + ?Sized>(rng: &mut R, shape: f64, rate: f64) -> Result<f64, SamplerError> {
    let g = Gamma::new(shape, 1.0 / rate).map_err(|_| SamplerError::Gamma { shape, rate })?;
    Ok(g.sample(rng))
}

/// bayesLife's `slice.sampling(x0, fun, width, low, up, maxit = 50)`, a slightly modified version
/// of Radford Neal's R code (17 March 2008): one update of `x0` for the log-density `logf`
/// restricted to `[low, up]`.
///
/// The initial interval of length `width` is placed at random around `x0`, stepped out at most
/// `maxit - 1` times in all (split at random between the two ends) while its ends lie inside
/// `[low, up]` and inside the slice, clipped to `[low, up]`, and then shrunk towards `x0` until a
/// point inside the slice is drawn.  Returns `x0` if the clipped interval is empty.
pub fn slice_sample<R, F>(
    rng: &mut R,
    x0: f64,
    mut logf: F,
    width: f64,
    low: f64,
    up: f64,
    maxit: usize,
) -> Result<f64, SamplerError>
where
    R: Rng + ?Sized,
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
pub fn rnorm_trunc<R: Rng + ?Sized>(
    rng: &mut R,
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
pub fn rgamma_ltrunc<R: Rng + ?Sized>(
    rng: &mut R,
    shape: f64,
    rate: f64,
    low: f64,
    events: &mut Events,
) -> Result<f64, SamplerError> {
    const MAXIT: usize = 10;
    let g = Gamma::new(shape, 1.0 / rate).map_err(|_| SamplerError::Gamma { shape, rate })?;
    let mut temp = -999.0;
    let mut i = 1;
    while temp < low && i <= MAXIT {
        temp = g.sample(rng);
        i += 1;
    }
    if i > MAXIT {
        temp = low;
        events.rgamma_ltrunc_maxit += 1;
    }
    Ok(temp)
}
