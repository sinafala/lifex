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
//!   `subnat.gap.estimates(annual = TRUE)`);
//! * [`GapOptions::impute_male_beyond_projection`]: every male year between a population's last
//!   male observation and the present year filled, however many there are (bayesLife stops when
//!   there are more than the prediction projects; not reported upstream, `docs/upstream-issues.md`).
//!
//! hett's `tlm` is ported line for line, on R's own least squares ([`crate::rlinalg`]: LINPACK
//! `dqrls` on the reference BLAS) and R's `nlm` ([`crate::nlm`]) for the degrees of freedom, so
//! the estimates equal R's bit for bit on Apple Silicon.

use crate::diagnostics::mean_r;
use crate::nlm::{NlmError, NlmOptions, NlmResult, nlm};
use crate::nmath::lgammafn;
use crate::projection::CountryTrajectories;
use crate::rlinalg::{LmError, LmFit, lm_fit, lm_wfit, mat_vec};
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
    /// `.do.jmale.predict` compares each year's female e0 with `max.e0.eq1.pred` in an `if`, so R
    /// stops at a NaN, which bayesLife's female projection leaves in the last year of a
    /// trajectory that fell below e0 0 the year before.  The string says where.
    #[error(
        "female e0 is NaN{0}: bayesLife's male projection stops here too (\"missing value where \
         TRUE/FALSE needed\"); a female trajectory that falls below e0 0 in the year before its \
         last is NaN in its last year (bayesLife issue #9; the fixes lower_bound and \
         stop_negative_e0 prevent it)"
    )]
    FemaleNaN(String),
    /// `.do.jmale.predict` fills a population's male years between its last male observation and
    /// the present year with the gaps' deterministic part times `W[time]`, where `W` has one value
    /// per projected year (`rep(1, nr.projections)`): with more years to fill than the prediction
    /// projects, the present year's male e0 and gap are NA, and R stops at the population's first
    /// trajectory, in the `while` that keeps a gap within its bounds.
    #[error(
        "population {code}'s male e0 ends {imputed} years before the present year, more than the \
         {projected} years the prediction projects: bayesLife's male projection stops here too \
         (\"missing value where TRUE/FALSE needed\"), because it weights the male years it fills \
         before the present year by a vector with one value per projected year, NA beyond them \
         (the fix impute_male_beyond_projection fills every year)"
    )]
    ImputedBeyondProjection {
        code: i64,
        imputed: usize,
        projected: usize,
    },
    #[error("least squares: {0}")]
    Lm(#[from] LmError),
    #[error("nlm: {0}")]
    Nlm(#[from] NlmError),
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
    /// Fill every male year between a population's last male observation and the present year
    /// (bayesLife: the male projection stops when there are more such years than projected
    /// years; [`GapError::ImputedBeyondProjection`]).
    pub impute_male_beyond_projection: bool,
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
            impute_male_beyond_projection: false,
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
    estimate_traced(data, opts, None)
}

/// [`estimate`], recording equation 1's `tlm` in `trace`.
pub fn estimate_traced(
    data: &GapData,
    opts: &GapOptions,
    trace: Option<&mut TlmTrace>,
) -> Result<GapEstimates, GapError> {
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
    let fit = tlm_traced(&x, &y, p, 2.0, trace)?;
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
#[derive(Clone, Debug, PartialEq)]
pub struct TlmFit {
    pub beta: Vec<f64>,
    /// the log scale (`scale.fit$coefficients[1]`)
    pub lambda: f64,
    pub dof: f64,
    pub iter: usize,
    /// the log-likelihood at the last iteration (minus `nlm`'s minimum)
    pub loglik: f64,
}

/// One iteration of `tlm` (iteration 0: the starting values).
#[derive(Clone, Debug, PartialEq)]
pub struct TlmIteration {
    pub iter: usize,
    pub dof: f64,
    pub loglik: f64,
    pub beta: Vec<f64>,
    pub lambda: f64,
    pub nlm: Option<NlmResult>,
    /// R's `sum(sqResid)` and `sum(sigmaI)` after the iteration's fits
    pub sum_sq: f64,
    pub sum_sigma: f64,
}

/// What `tlm` did, for tests against R: every iteration, every evaluation of `dof.profile`
/// (iteration, dof, value) and the first iteration's vectors.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TlmTrace {
    pub iterations: Vec<TlmIteration>,
    pub evals: Vec<(usize, f64, f64)>,
    /// (sqResid, sigmaI, orthoI, randCoef) of the first iteration, before `nlm`
    pub first: Option<[Vec<f64>; 4]>,
}

/// R's `Gamma(link = "log")$linkinv`: `pmax(exp(eta), .Machine$double.eps)`.
fn linkinv(eta: f64) -> f64 {
    let v = eta.exp();
    if v.is_nan() { v } else { v.max(f64::EPSILON) }
}

/// R's `sum` of a double vector (accumulated in order; R's long double is a double on arm64).
fn rsum(x: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for v in x {
        s += v;
    }
    s
}

/// hett's log-likelihood `const - sum(log(sigmaI))/2 - sum(((dof + 1)/2) * log(1 + (sqResid/sigmaI)/dof))`
/// with `const = -n lgamma(1/2) - n lgamma(dof/2) - (n/2) log(dof) + n lgamma((dof + 1)/2)`, in R's
/// order of operations.
fn t_loglik(dof: f64, sigma: &[f64], sq: &[f64]) -> f64 {
    let nf = sq.len() as f64;
    let c = -nf * lgammafn(0.5) - nf * lgammafn(dof / 2.0) - (nf / 2.0) * dof.ln()
        + nf * lgammafn((dof + 1.0) / 2.0);
    let half = (dof + 1.0) / 2.0;
    let mut s_log = 0.0f64;
    let mut s_t = 0.0f64;
    for (s, r) in sigma.iter().zip(sq) {
        s_log += s.ln();
        s_t += half * (1.0 + (r / s) / dof).ln();
    }
    c - s_log / 2.0 - s_t
}

/// hett's `dof.profile` for the constant scale model (`Z` a column of ones): minus the
/// log-likelihood at `dof`, with the scale profiled out.  R computes
/// `Z %*% crossprod(solve(crossprod(Z)), t(Z)) %*% rep(2 * (log(dof) - log(dof + 1)), n)` with an
/// n x n matrix whose entries are 1/n; every entry of the product is the same fused sum of n terms
/// (BLAS `dgemv`), which lifex computes once.
fn dof_profile(dof: f64, sq: &[f64], ortho: &[f64]) -> f64 {
    let n = sq.len();
    let s = 1.0 / n as f64;
    let c = 2.0 * (dof.ln() - (dof + 1.0).ln());
    let mut v = 0.0f64;
    for _ in 0..n {
        v = c.mul_add(s, v);
    }
    let ev = v.exp();
    let sigma: Vec<f64> = ortho.iter().map(|o| o * ev).collect();
    -t_loglik(dof, &sigma, sq)
}

fn full_rank(fit: &LmFit, p: usize, what: &str) -> Result<(), GapError> {
    if fit.rank < p {
        return Err(GapError::Singular(format!(
            "{what}: rank {} < {p} (R's lm.fit would give NA coefficients)",
            fit.rank
        )));
    }
    Ok(())
}

/// hett 0.3-3's `tlm(y ~ X, sform = ~ 1, estDof = TRUE, start = list(dof = start_dof))`, line
/// for line: least-squares starting values, then the location, scale and degrees of freedom in
/// turn until the log-likelihood changes by at most 1e-7 (at most 50 iterations).  The fits are
/// R's `lm.fit` and `lm.wfit` ([`crate::rlinalg`]) and the degrees of freedom R's `nlm`
/// ([`crate::nlm`]) on `dof.profile`, so the estimates equal R's bit for bit on Apple Silicon.
pub fn tlm(x: &[Vec<f64>], y: &[f64], p: usize, start_dof: f64) -> Result<TlmFit, GapError> {
    tlm_traced(x, y, p, start_dof, None)
}

/// [`tlm`], recording every step in `trace`.
pub fn tlm_traced(
    x: &[Vec<f64>],
    y: &[f64],
    p: usize,
    start_dof: f64,
    mut trace: Option<&mut TlmTrace>,
) -> Result<TlmFit, GapError> {
    const EPSILON: f64 = 1e-7;
    const MAXIT: usize = 50;
    let n = y.len();
    let mut xc = vec![0.0f64; n * p];
    for (i, row) in x.iter().enumerate() {
        for j in 0..p {
            xc[i + j * n] = row[j];
        }
    }
    let ones = vec![1.0f64; n];
    // starting values
    let init = lm_fit(&xc, n, p, y)?;
    full_rank(&init, p, "the starting fit")?;
    let mut fixed = init.coefficients;
    let mut sq: Vec<f64> = init.residuals.iter().map(|r| r * r).collect();
    let zin: Vec<f64> = sq
        .iter()
        .map(|&s| (s + (if s == 0.0 { 1.0 } else { 0.0 }) / 6.0).ln())
        .collect();
    let disp = lm_fit(&ones, n, 1, &zin)?;
    let mut lambda = disp.coefficients[0];
    let mut sigma: Vec<f64> = disp.fitted.iter().map(|&e| linkinv(e)).collect();
    let mut dof = start_dof;
    let mut rand: Vec<f64> = (0..n)
        .map(|i| (dof + 1.0) / (dof + sq[i] / sigma[i]))
        .collect();
    let mut ll = t_loglik(dof, &sigma, &sq);
    let mut ll_prev = ll + 1.0;
    // apply(crossprod(solve(crossprod(Z)), t(Z)), 1, sum): n terms of 1/n
    let inv_n = 1.0 / n as f64;
    let mut ortho_comp = 0.0f64;
    for _ in 0..n {
        ortho_comp += inv_n;
    }
    if let Some(t) = trace.as_deref_mut() {
        t.iterations.push(TlmIteration {
            iter: 0,
            dof,
            loglik: ll,
            beta: fixed.clone(),
            lambda,
            nlm: None,
            sum_sq: rsum(&sq),
            sum_sigma: rsum(&sigma),
        });
    }
    let mut iter = 0;
    while (ll - ll_prev).abs() > EPSILON && iter < MAXIT {
        // location
        let mscale = (dof + 1.0) / (dof + 3.0);
        let xb = mat_vec(&xc, n, &fixed);
        let mean_y: Vec<f64> = (0..n)
            .map(|i| (y[i] - xb[i]) * (rand[i] / mscale) + xb[i])
            .collect();
        let w: Vec<f64> = sigma.iter().map(|s| mscale / s).collect();
        let mf = lm_wfit(&xc, n, p, &mean_y, &w)?;
        full_rank(&mf, p, "the location fit")?;
        fixed = mf.coefficients;
        let xb = mat_vec(&xc, n, &fixed);
        sq = (0..n)
            .map(|i| {
                let r = y[i] - xb[i];
                r * r
            })
            .collect();
        // scale
        let tscale = 1.0 - 3.0 / (dof + 3.0);
        let scale = 1.0 / tscale;
        let disp_y: Vec<f64> = (0..n)
            .map(|i| scale * (((sq[i] * rand[i]) / sigma[i]) - 1.0) + lambda)
            .collect();
        let df = lm_wfit(&ones, n, 1, &disp_y, &vec![tscale; n])?;
        lambda = df.coefficients[0];
        sigma = df.fitted.iter().map(|&e| linkinv(e)).collect();
        let e = (ortho_comp * (2.0 * (dof.ln() - (dof + 1.0).ln()))).exp();
        let ortho: Vec<f64> = sigma.iter().map(|s| s / e).collect();
        rand = (0..n)
            .map(|i| (dof + 1.0) / (dof + sq[i] / sigma[i]))
            .collect();
        ll_prev = ll;
        let it = iter + 1;
        if let Some(t) = trace.as_deref_mut()
            && iter == 0
        {
            t.first = Some([sq.clone(), sigma.clone(), ortho.clone(), rand.clone()]);
        }
        // degrees of freedom
        let mut evals: Vec<(usize, f64, f64)> = Vec::new();
        let record = trace.is_some();
        let mut prof = |d: &[f64]| {
            let v = dof_profile(d[0], &sq, &ortho);
            if record {
                evals.push((it, d[0], v));
            }
            v
        };
        let opt = nlm(&mut prof, &[dof], &NlmOptions::default())?;
        dof = opt.estimate[0];
        ll = -opt.minimum;
        iter += 1;
        if let Some(t) = trace.as_deref_mut() {
            t.evals.extend(evals);
            t.iterations.push(TlmIteration {
                iter,
                dof,
                loglik: ll,
                beta: fixed.clone(),
                lambda,
                nlm: Some(opt),
                sum_sq: rsum(&sq),
                sum_sigma: rsum(&sigma),
            });
        }
    }
    Ok(TlmFit {
        beta: fixed,
        lambda,
        dof,
        iter,
        loglik: ll,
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

/// One male trajectory of `.do.jmale.predict` (its `predict.one.trajectory`): from the gap
/// `gprev0` of the year before, for each year the gap by equation 1 (female e0 at most
/// `opts.max_e0_eq1_pred`) or equation 2, redrawn until it lies in [min(previous gap,
/// gap_lim[0]), gap_lim[1]], and male e0 = female e0 - gap.  `e53` is the country's female e0 in
/// the covariate's year.  With `determ` the gaps are the equations' deterministic parts and
/// nothing is drawn (bayesLife's imputation of the years before the present year).
#[allow(clippy::too_many_arguments)]
pub fn male_path<S: RandomSource + ?Sized>(
    gprev0: f64,
    e53: f64,
    ftraj: &[f64],
    determ: bool,
    est: &GapEstimates,
    opts: &GapOptions,
    rng: &mut S,
) -> Result<Vec<f64>, GapError> {
    const MAX_DRAWS: usize = 10_000_000;
    let c = &est.eq1_coef;
    let maxe0 = opts.max_e0_eq1_pred;
    let mut gprev = gprev0;
    let mut m = Vec::with_capacity(ftraj.len());
    for &f in ftraj {
        if f.is_nan() {
            return Err(GapError::FemaleNaN(String::new()));
        }
        let gt;
        if f <= maxe0 {
            let det = c[0] + c[2] * gprev + c[1] * e53 + c[3] * f + c[4] * (f - 75.0).max(0.0);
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
}

/// `.do.jmale.predict`: male e0 trajectories from the female ones, country by country, in
/// bayesLife's order of draws.  Returns the male trajectories and each country's male e0 with
/// the years between its last observation and the present year filled deterministically.
///
/// As in bayesLife, a population whose male e0 ends more years before the present year than the
/// female trajectories project stops the projection ([`GapError::ImputedBeyondProjection`]),
/// unless `opts.impute_male_beyond_projection`; the years it fills within the projection's length
/// have weight 1 in bayesLife, so their values are the same either way.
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
        let one = |gprev0: f64, ftraj: &[f64], determ: bool, rng: &mut S| {
            male_path(gprev0, e53, ftraj, determ, est, opts, rng)
        };
        let mut male = inp.male.to_vec();
        let tc = male.iter().rposition(|v| !v.is_nan()).expect("male data");
        let mut g1 = inp.female[tc] - male[tc];
        let at = |what: String| {
            move |e| match e {
                GapError::FemaleNaN(_) => GapError::FemaleNaN(what),
                e => e,
            }
        };
        if tc < present_index {
            // bayesLife's weights of the filled years: one per projected year (nr.projections)
            let imputed = present_index - tc;
            let projected = female_traj[k].traj.len().saturating_sub(1);
            let fill =
                one(g1, &inp.female[tc + 1..=present_index], true, rng).map_err(at(format!(
                    " in population {}'s years before the present year",
                    inp.code
                )))?;
            // R fills every year, NA beyond the weights, and stops at the first trajectory
            if imputed > projected && !opts.impute_male_beyond_projection {
                return Err(GapError::ImputedBeyondProjection {
                    code: inp.code,
                    imputed,
                    projected,
                });
            }
            male[tc + 1..=present_index].copy_from_slice(&fill);
            g1 = inp.female[present_index] - male[present_index];
        }
        let ft = &female_traj[k];
        let ntr = ft.traj[0].len();
        let mut traj: Vec<Vec<f64>> = vec![Vec::with_capacity(ntr); ft.traj.len()];
        for j in 0..ntr {
            traj[0].push(male[present_index]);
            let fpath: Vec<f64> = ft.traj[1..].iter().map(|row| row[j]).collect();
            let mpath = one(g1, &fpath, false, rng).map_err(at(
                match fpath.iter().position(|v| v.is_nan()) {
                    Some(t) => format!(
                        " in population {}'s trajectory {}, year {}",
                        inp.code,
                        j + 1,
                        ft.years[t + 1]
                    ),
                    None => String::new(),
                },
            ))?;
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
