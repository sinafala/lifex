//! The joint female-male gap model of bayesLife 5.3-1 (Raftery, Lalic and Gerland 2014):
//! `e0.jmale.estimate` (two t-regressions, through hett 0.3-3's `tlm`) and `.do.jmale.predict`
//! (male e0 from each female trajectory).
//!
//! The gap G = female e0 - male e0 follows, while female e0 is at most 86 (equation 1),
//!
//! ```text
//! G_t = b0 + b1 e0F(ref year) + b2 G_{t-1} + b3 e0F_t + b4 (e0F_t - 75)_+ + sigma1 t(dof1),
//! ```
//!
//! fitted on the population-years with female e0 at most 83, and above 86 a random walk
//! (equation 2) whose sigma2 is the root mean square of the yearly changes of the gap where
//! female e0 exceeds 83.  A projected gap is redrawn until it lies in
//! [min(previous gap, 0), 18].
//!
//! bayesLife's behaviour is the default.  MDMx's fixes are options, each linked to the issue it
//! answers:
//! * [`GapOptions::ref_year`]: the year of the covariate when the data end before 1953
//!   (bayesLife issue #10, <https://github.com/PPgp/bayesLife/issues/10>; MDMx's BL-5);
//! * [`GapOptions::min_n_e0d75`]: equation 1 without its (e0F - 75)_+ term when fewer
//!   population-years have female e0 in (75, 83] (bayesLife issue #11; MDMx's BL-6);
//! * [`GapOptions::eq2_sigma_fallback`]: equation 2's sigma when it cannot be estimated
//!   (bayesLife issue #11; MDMx uses bayesLife's own annual value, 0.3429213, from
//!   `subnat.gap.estimates(annual = TRUE)`).
//!
//! hett's `tlm` re-estimates the degrees of freedom at every iteration with R's `nlm`; lifex
//! maximises the same one-dimensional profile likelihood with its own optimiser, so the
//! estimates agree with R's to the precision of `nlm`, not bit for bit.

use crate::diagnostics::mean_r;
use crate::nmath::ln_gamma;
use crate::projection::CountryTrajectories;
use crate::samplers::{RandomSource, rnorm, rt};
use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum GapError {
    #[error(
        "the gap model's covariate year {0} is not in the data (bayesLife issue #10; set ref_year)"
    )]
    RefYear(i32),
    #[error("equation 1 cannot be fitted: {0} (bayesLife issue #11; see min_n_e0d75)")]
    Singular(String),
    #[error("a projected gap could not be drawn within its bounds in {0} tries")]
    Resample(usize),
}

/// Settings of the gap model: bayesLife's defaults, and MDMx's fixes as options.
#[derive(Clone, Debug, PartialEq)]
pub struct GapOptions {
    /// Equation 1 is fitted on female e0 at most this (bayesLife: 83).
    pub max_e0_eq1: f64,
    /// Equation 1 is used for projected female e0 at most this (bayesLife: 86).
    pub max_e0_eq1_pred: f64,
    /// The bounds of a projected gap (bayesLife: [0, 18]; the lower bound is
    /// min(previous gap, 0)).
    pub gap_lim: [f64; 2],
    /// The covariate's year (bayesLife: 1953; MDMx's BL-5 for earlier data).
    pub ref_year: i32,
    /// MDMx's BL-6: leave out (e0F - 75)_+ when fewer population-years have it positive.
    pub min_n_e0d75: Option<usize>,
    /// MDMx: equation 2's sigma when it cannot be estimated.
    pub eq2_sigma_fallback: Option<f64>,
}

impl Default for GapOptions {
    fn default() -> Self {
        GapOptions {
            max_e0_eq1: 83.0,
            max_e0_eq1_pred: 86.0,
            gap_lim: [0.0, 18.0],
            ref_year: 1953,
            min_n_e0d75: None,
            eq2_sigma_fallback: None,
        }
    }
}

impl GapOptions {
    /// MDMx's settings (`R/bayeslife_patches.R` and `R/bayeslife_forecast.R`).
    pub fn mdmx(ref_year: i32) -> Self {
        GapOptions {
            ref_year,
            min_n_e0d75: Some(10),
            eq2_sigma_fallback: Some(0.3429213),
            ..Default::default()
        }
    }
}

/// The estimates (`e0.jmale.estimate`'s value).
#[derive(Clone, Debug, PartialEq)]
pub struct GapEstimates {
    /// (Intercept), e0.1953, Gprev, e0, e0d75
    pub eq1_coef: [f64; 5],
    pub eq1_sigma: f64,
    pub eq1_dof: f64,
    /// equation 2: the coefficient of Gprev (1 with bayesLife's constant gap)
    pub eq2_gprev: f64,
    pub eq2_sigma: f64,
    /// None: normal errors (bayesLife's constant gap)
    pub eq2_dof: Option<f64>,
    pub n_eq1: usize,
    pub n_eq2: usize,
    /// MDMx's BL-6 acted
    pub e0d75_dropped: bool,
    /// equation 2's sigma was the fallback
    pub eq2_sigma_substituted: bool,
    pub tlm_iterations: usize,
}

/// The female and male e0 of the estimation countries, by year (NaN where not observed).
pub struct GapData<'a> {
    pub years: &'a [i32],
    pub female: Vec<&'a [f64]>,
    pub male: Vec<&'a [f64]>,
}

/// `e0.jmale.estimate` with bayesLife's defaults (`estDof.eq1 = TRUE`, `start.eq1 = list(dof = 2)`,
/// `constant.gap.eq2 = TRUE`).
pub fn estimate(data: &GapData, opts: &GapOptions) -> Result<GapEstimates, GapError> {
    let nt = data.years.len();
    let first_year = opts.ref_year.max(data.years[0]);
    let fy = data
        .years
        .iter()
        .position(|&y| y == first_year)
        .ok_or(GapError::RefYear(first_year))?;
    // the rows, in R's order (country by country, years 2..T)
    let mut eq1: Vec<[f64; 6]> = Vec::new(); // G, e0.1953, Gprev, e0, e0d75, (unused)
    let mut eq2_sq: Vec<f64> = Vec::new();
    for c in 0..data.female.len() {
        let (f, m) = (data.female[c], data.male[c]);
        let e53 = f[fy];
        for t in 1..nt {
            let g = f[t] - m[t];
            let gprev = f[t - 1] - m[t - 1];
            let e0 = f[t];
            let e0d75 = if (e0 - 75.0).is_nan() {
                f64::NAN
            } else {
                (e0 - 75.0).max(0.0)
            };
            let row = [g, e53, gprev, e0, e0d75, 0.0];
            if row[..5].iter().any(|v| v.is_nan()) {
                continue;
            }
            if e0 <= opts.max_e0_eq1 {
                eq1.push(row);
            } else {
                let d = g - gprev;
                eq2_sq.push(d * d);
            }
        }
    }
    let n_pos = eq1.iter().filter(|r| r[4] > 0.0).count();
    let drop = opts.min_n_e0d75.is_some_and(|k| n_pos < k);
    let p = if drop { 4 } else { 5 };
    let y: Vec<f64> = eq1.iter().map(|r| r[0]).collect();
    let x: Vec<Vec<f64>> = eq1
        .iter()
        .map(|r| {
            let mut v = vec![1.0, r[1], r[2], r[3]];
            if !drop {
                v.push(r[4]);
            }
            v
        })
        .collect();
    let fit = tlm(&x, &y, p, 2.0)?;
    let mut coef = [0.0; 5];
    coef[..p].copy_from_slice(&fit.beta);
    let mut eq2_sigma = mean_r(&eq2_sq).sqrt();
    let mut substituted = false;
    if !eq2_sigma.is_finite()
        && let Some(s) = opts.eq2_sigma_fallback
    {
        eq2_sigma = s;
        substituted = true;
    }
    Ok(GapEstimates {
        eq1_coef: coef,
        eq1_sigma: fit.lambda.exp().sqrt(),
        eq1_dof: fit.dof,
        eq2_gprev: 1.0,
        eq2_sigma,
        eq2_dof: None,
        n_eq1: y.len(),
        n_eq2: eq2_sq.len(),
        e0d75_dropped: drop,
        eq2_sigma_substituted: substituted,
        tlm_iterations: fit.iter,
    })
}

/// The result of hett's `tlm(G ~ ., estDof = TRUE)` with a constant scale model.
pub struct TlmFit {
    pub beta: Vec<f64>,
    /// the log scale (`scale.fit$coefficients[1]`)
    pub lambda: f64,
    pub dof: f64,
    pub iter: usize,
}

/// Weighted least squares by Householder QR (R's `lm.wfit` for a full-rank design): returns the
/// coefficients.
fn wls(x: &[Vec<f64>], y: &[f64], w: &[f64], p: usize) -> Result<Vec<f64>, GapError> {
    let n = y.len();
    let mut a: Vec<Vec<f64>> = (0..p)
        .map(|j| (0..n).map(|i| x[i][j] * w[i].sqrt()).collect())
        .collect();
    let mut b: Vec<f64> = (0..n).map(|i| y[i] * w[i].sqrt()).collect();
    // a column whose remaining norm falls below 1e-7 of its own norm is collinear with the
    // earlier ones (the tolerance of R's dqrdc2)
    let col_norm: Vec<f64> = a
        .iter()
        .map(|c| c.iter().map(|v| v * v).sum::<f64>().sqrt())
        .collect();
    for k in 0..p {
        let norm = a[k][k..].iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm < 1e-7 * col_norm[k] || norm == 0.0 {
            return Err(GapError::Singular(format!(
                "column {} is collinear with the others",
                k + 1
            )));
        }
        let alpha = if a[k][k] > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = a[k][k..].to_vec();
        v[0] -= alpha;
        let vnorm2: f64 = v.iter().map(|t| t * t).sum();
        if vnorm2 == 0.0 {
            continue;
        }
        for col in a.iter_mut().skip(k) {
            let dot: f64 = v.iter().zip(&col[k..]).map(|(a, b)| a * b).sum();
            let f = 2.0 * dot / vnorm2;
            for (t, vi) in v.iter().enumerate() {
                col[k + t] -= f * vi;
            }
        }
        let dot: f64 = v.iter().zip(&b[k..]).map(|(a, b)| a * b).sum();
        let f = 2.0 * dot / vnorm2;
        for (t, vi) in v.iter().enumerate() {
            b[k + t] -= f * vi;
        }
    }
    let mut beta = vec![0.0; p];
    for k in (0..p).rev() {
        let mut s = b[k];
        for j in k + 1..p {
            s -= a[j][k] * beta[j];
        }
        beta[k] = s / a[k][k];
    }
    Ok(beta)
}

/// R's `Gamma(link = "log")$linkinv`: `pmax(exp(eta), .Machine$double.eps)`.
fn linkinv(eta: f64) -> f64 {
    eta.exp().max(f64::EPSILON)
}

/// hett's `dof.profile` for a constant scale: minus the log-likelihood at `dof` with the scale
/// profiled out.
fn dof_profile(dof: f64, sq_resid: &[f64], ortho: f64) -> f64 {
    let n = sq_resid.len() as f64;
    let sigma = ortho * (2.0 * (dof.ln() - (dof + 1.0).ln())).exp();
    let const_ = -n * ln_gamma(0.5) - n * ln_gamma(dof / 2.0) - (n / 2.0) * dof.ln()
        + n * ln_gamma((dof + 1.0) / 2.0);
    let mut s = 0.0;
    for &r in sq_resid {
        s += ((dof + 1.0) / 2.0) * (1.0 + (r / sigma) / dof).ln();
    }
    -(const_ - n * sigma.ln() / 2.0 - s)
}

/// The minimum of `dof_profile` over dof > 0, by golden-section search on log(dof) and then
/// parabolic refinement (a substitute for R's `nlm`, see the module notes).
fn minimise_dof(sq_resid: &[f64], ortho: f64, start: f64) -> (f64, f64) {
    let f = |ld: f64| dof_profile(ld.exp(), sq_resid, ortho);
    // bracket around the start on the log scale
    let (mut a, mut b) = (start.ln() - 1.0, start.ln() + 1.0);
    while f(a) < f(a + 1e-3) && a > -20.0 {
        a -= 1.0;
    }
    while f(b) < f(b - 1e-3) && b < 30.0 {
        b += 1.0;
    }
    let gr = (5f64.sqrt() - 1.0) / 2.0;
    let (mut c, mut d) = (b - gr * (b - a), a + gr * (b - a));
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..200 {
        if (b - a).abs() < 1e-13 {
            break;
        }
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - gr * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + gr * (b - a);
            fd = f(d);
        }
    }
    let ld = (a + b) / 2.0;
    (ld.exp(), f(ld))
}

/// hett's `tlm(y ~ X, sform = ~ 1, estDof = TRUE, start = list(dof = start_dof))`.
pub fn tlm(x: &[Vec<f64>], y: &[f64], p: usize, start_dof: f64) -> Result<TlmFit, GapError> {
    const EPS: f64 = 1e-7;
    const MAXIT: usize = 50;
    let n = y.len();
    let nf = n as f64;
    let ones = vec![1.0; n];
    let fitted = |beta: &[f64]| -> Vec<f64> {
        x.iter()
            .map(|r| r.iter().zip(beta).map(|(a, b)| a * b).sum())
            .collect()
    };
    // starting values: least squares, then the log of the mean squared residual
    let mut beta = wls(x, y, &ones, p)?;
    let mut fit = fitted(&beta);
    let mut sq: Vec<f64> = (0..n).map(|i| (y[i] - fit[i]).powi(2)).collect();
    let z: Vec<f64> = sq
        .iter()
        .map(|&s| (s + if s == 0.0 { 1.0 / 6.0 } else { 0.0 }).ln())
        .collect();
    let mut lambda = wls(&vec![vec![1.0]; n], &z, &ones, 1)?[0];
    let mut sigma = linkinv(lambda);
    let mut dof = start_dof;
    let mut rand: Vec<f64> = sq.iter().map(|s| (dof + 1.0) / (dof + s / sigma)).collect();
    let loglik = |dof: f64, sigma: f64, sq: &[f64]| -> f64 {
        let c = -nf * ln_gamma(0.5) - nf * ln_gamma(dof / 2.0) - (nf / 2.0) * dof.ln()
            + nf * ln_gamma((dof + 1.0) / 2.0);
        let mut s = 0.0;
        for &r in sq {
            s += ((dof + 1.0) / 2.0) * (1.0 + (r / sigma) / dof).ln();
        }
        c - nf * sigma.ln() / 2.0 - s
    };
    let mut ll = loglik(dof, sigma, &sq);
    let mut ll_prev = ll + 1.0;
    let mut iter = 0;
    while (ll - ll_prev).abs() > EPS && iter < MAXIT {
        // location
        let mscale = (dof + 1.0) / (dof + 3.0);
        let mean_y: Vec<f64> = (0..n)
            .map(|i| (y[i] - fit[i]) * (rand[i] / mscale) + fit[i])
            .collect();
        let w: Vec<f64> = vec![mscale / sigma; n];
        beta = wls(x, &mean_y, &w, p)?;
        fit = fitted(&beta);
        sq = (0..n).map(|i| (y[i] - fit[i]).powi(2)).collect();
        // scale
        let tscale = 1.0 - 3.0 / (dof + 3.0);
        let scale = 1.0 / tscale;
        let disp_y: Vec<f64> = (0..n)
            .map(|i| scale * ((sq[i] * rand[i]) / sigma - 1.0) + lambda)
            .collect();
        lambda = wls(&vec![vec![1.0]; n], &disp_y, &vec![tscale; n], 1)?[0];
        sigma = linkinv(lambda);
        let ortho = sigma / (2.0 * (dof.ln() - (dof + 1.0).ln())).exp();
        rand = sq.iter().map(|s| (dof + 1.0) / (dof + s / sigma)).collect();
        ll_prev = ll;
        let (d, fmin) = minimise_dof(&sq, ortho, dof);
        dof = d;
        ll = -fmin;
        iter += 1;
    }
    Ok(TlmFit {
        beta,
        lambda,
        dof,
        iter,
    })
}

/// One country's inputs to the male projection.
pub struct MaleInputs<'a> {
    pub code: i64,
    /// female e0 by year with the projected medians in the years between the last observation
    /// and the present year (bayesLife's `e0.matrix.reconstructed`)
    pub female: &'a [f64],
    /// male e0 by year (NaN where not observed)
    pub male: &'a [f64],
}

/// `.do.jmale.predict`: male e0 trajectories from the female ones, country by country, in
/// bayesLife's order of draws.  Returns the male trajectories and each country's male e0 with
/// the years between its last observation and the present year filled deterministically.
#[allow(clippy::too_many_arguments)]
pub fn predict_male<S: RandomSource + ?Sized>(
    years: &[i32],
    present_index: usize,
    inputs: &[MaleInputs],
    female_traj: &[CountryTrajectories],
    est: &GapEstimates,
    opts: &GapOptions,
    rng: &mut S,
) -> Result<(Vec<CountryTrajectories>, Vec<Vec<f64>>), GapError> {
    const MAX_DRAWS: usize = 10_000_000;
    let c = &est.eq1_coef;
    let maxe0 = opts.max_e0_eq1_pred;
    let mut out = Vec::with_capacity(inputs.len());
    let mut male_rec = Vec::with_capacity(inputs.len());
    for (k, inp) in inputs.iter().enumerate() {
        let first_obs = inp
            .female
            .iter()
            .position(|v| !v.is_nan())
            .expect("female data");
        let first_year = opts.ref_year.max(years[first_obs]);
        let fy = years
            .iter()
            .position(|&y| y == first_year)
            .ok_or(GapError::RefYear(first_year))?;
        let e53 = inp.female[fy];
        let one = |gprev0: f64,
                   ftraj: &[f64],
                   determ: bool,
                   rng: &mut S|
         -> Result<Vec<f64>, GapError> {
            let mut gprev = gprev0;
            let mut m = Vec::with_capacity(ftraj.len());
            for &f in ftraj {
                let gt;
                if f <= maxe0 {
                    let det =
                        c[0] + c[2] * gprev + c[1] * e53 + c[3] * f + c[4] * (f - 75.0).max(0.0);
                    if determ {
                        gt = det;
                    } else {
                        let mut g = det + est.eq1_sigma * rt(rng, est.eq1_dof);
                        let mut n = 1;
                        while g < gprev.min(opts.gap_lim[0]) || g > opts.gap_lim[1] {
                            g = det + est.eq1_sigma * rt(rng, est.eq1_dof);
                            n += 1;
                            if n > MAX_DRAWS {
                                return Err(GapError::Resample(MAX_DRAWS));
                            }
                        }
                        gt = g;
                    }
                } else {
                    let det = est.eq2_gprev * gprev;
                    if determ {
                        gt = det;
                    } else {
                        let err = |rng: &mut S| match est.eq2_dof {
                            None => rnorm(rng, 0.0, est.eq2_sigma),
                            Some(d) => est.eq2_sigma * rt(rng, d),
                        };
                        let mut g = det + err(rng);
                        let mut n = 1;
                        while g < gprev.min(opts.gap_lim[0]) || g > opts.gap_lim[1] {
                            g = det + err(rng);
                            n += 1;
                            if n > MAX_DRAWS {
                                return Err(GapError::Resample(MAX_DRAWS));
                            }
                        }
                        gt = g;
                    }
                }
                m.push(f - gt);
                gprev = gt;
            }
            Ok(m)
        };
        let mut male = inp.male.to_vec();
        let tc = male.iter().rposition(|v| !v.is_nan()).expect("male data");
        let mut g1 = inp.female[tc] - male[tc];
        if tc < present_index {
            let fill = one(g1, &inp.female[tc + 1..=present_index], true, rng)?;
            male[tc + 1..=present_index].copy_from_slice(&fill);
            g1 = inp.female[present_index] - male[present_index];
        }
        let ft = &female_traj[k];
        let ntr = ft.traj[0].len();
        let mut traj: Vec<Vec<f64>> = vec![Vec::with_capacity(ntr); ft.traj.len()];
        for j in 0..ntr {
            traj[0].push(male[present_index]);
            let fpath: Vec<f64> = ft.traj[1..].iter().map(|row| row[j]).collect();
            let mpath = one(g1, &fpath, false, rng)?;
            for (t, v) in mpath.into_iter().enumerate() {
                traj[t + 1].push(v);
            }
        }
        out.push(CountryTrajectories {
            code: inp.code,
            years: ft.years.clone(),
            traj,
            reconstructed: Vec::new(),
        });
        male_rec.push(male);
    }
    Ok((out, male_rec))
}
