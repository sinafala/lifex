//! The Raftery-Lewis diagnostic as MDMx's bayesLife runs compute it: coda 0.19-4.1's
//! `raftery.diag` ([`raftery_diag`]) and the wrapper that bayesLife 5.3-1's `e0.diagnose` uses,
//! bayesTFR 7.4-5's `.do.diagnose` and `tfr.raftery.diag` ([`e0_diagnose`]).
//!
//! `e0.diagnose(sim.dir, thin, burnin, express = FALSE)` runs Raftery and Lewis's method on the
//! stored chains, after burn-in and thinned to `thin` iterations, for q = 0.025 and q = 0.975
//! with accuracy r = 0.0125 and probability s = 0.95: first on the world parameters, then on each
//! population's six parameters.  For each parameter, quantile and chain it finds the required
//! number of iterations N (in iterations of the sampler); takes its median over the chains;
//! for the populations' parameters, the maximum over populations of each kind (`Triangle.c_1`,
//! ..., `z.c`).  A parameter whose median N, at either quantile, exceeds the iterations run
//! (summed over chains, after burn-in) is not converged; `iter.needed` is the largest shortfall,
//! and the status is green when there is none.  (bayesTFR also computes each parameter's thinning
//! for independence, `diag.thin.indep`; it enters neither the status nor `iter.needed` and is not
//! ported.)
//!
//! bayesTFR issue #15 (<https://github.com/PPgp/bayesTFR/issues/15>): with `rm.const.pars = TRUE`
//! the parameters that are constant are dropped chain by chain, so a parameter constant in some
//! chains only leaves the chains with different variables, and coda stops with "Different number
//! of variables in each chain"; chains shorter than the method's minimum stop with "Problem in
//! e0.raftery.diag".  By default lifex fails in the same cases with the same messages
//! ([`DiagnoseError`]); with [`RafteryOptions::fix_bayestfr_15`] the parameters constant in any
//! chain are dropped from every chain (and listed), and short chains give
//! [`DiagnoseError::TooShort`] with the minimum.

use crate::diagnostics::mean_r;
use crate::mcmc::{COUNTRY_NAMES, Draws, WORLD_NAMES};
use crate::rrng::qnorm_std;
use thiserror::Error;

/// R's `NA_integer_` as an absent value.
pub type RInt = Option<i32>;

/// One row of `raftery.diag`'s `resmatrix`: the burn-in M, the total N, the lower bound Nmin and
/// the dependence factor I (`None` where R has `NA`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RlRow {
    pub m: RInt,
    pub n: RInt,
    pub nmin: i32,
    pub i: Option<f64>,
    /// The thinning (in iterations) at which the dichotomised chain was judged first-order
    /// Markov (`kthin`; not in R's value).
    pub kthin: f64,
}

#[derive(Debug, Error, Clone, PartialEq)]
pub enum RlError {
    /// `raftery.diag`'s "Error" result: fewer draws than the minimum.
    #[error(
        "You need a sample size of at least {nmin} with these values of q, r and s ({niter} draws)"
    )]
    TooShort { nmin: i32, niter: usize },
    /// The thinning search ran out of draws; R stops inside `table()`.
    #[error(
        "the Raftery-Lewis thinning search reached {kthin} iterations with {left} draws left (R stops: \
         \"all arguments must have the same length\")"
    )]
    Exhausted { kthin: f64, left: usize },
}

/// R's `quantile(x, prob)` with its default type 7 (fuzz 0), for one probability.
pub fn quantile7(x: &[f64], prob: f64) -> f64 {
    let n = x.len();
    if n == 0 {
        return f64::NAN;
    }
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let index = 1.0 + (n as f64 - 1.0).max(0.0) * prob;
    let lo = index.floor();
    let hi = index.ceil();
    let qs = s[lo as usize - 1];
    let xhi = s[hi as usize - 1];
    if index > lo && xhi != qs {
        let h = index - lo;
        (1.0 - h) * qs + h * xhi
    } else {
        qs
    }
}

/// R's `R_pow_di(x, n)`: x to an integer power by repeated squaring.
pub fn r_pow_di(mut x: f64, mut n: i32) -> f64 {
    let mut xn = 1.0;
    if x.is_nan() {
        return x;
    }
    if n != 0 {
        if !x.is_finite() {
            return crate::mortcast::r_pow(x, n as f64);
        }
        let neg = n < 0;
        if neg {
            n = -n;
        }
        loop {
            if n & 1 != 0 {
                xn *= x;
            }
            n >>= 1;
            if n != 0 {
                x *= x;
            } else {
                break;
            }
        }
        if neg {
            xn = 1.0 / xn;
        }
    }
    xn
}

/// R's `signif(x, digits)` (nmath's `fprec`).
pub fn signif(x: f64, digits: i32) -> f64 {
    const MAX10E: i32 = 308; // DBL_MAX_10_EXP
    if x.is_nan() {
        return x;
    }
    if !x.is_finite() || x == 0.0 {
        return x;
    }
    let dig = digits.clamp(1, 22);
    if digits > 22 {
        return x;
    }
    let (sgn, x) = if x < 0.0 { (-1.0, -x) } else { (1.0, x) };
    let l10 = x.log10();
    let mut e10 = dig - 1 - l10.floor() as i32;
    if l10.abs() < (MAX10E - 2) as f64 {
        let mut p10 = 1.0;
        if e10 > MAX10E {
            p10 = r_pow_di(10.0, e10 - MAX10E);
            e10 = MAX10E;
        }
        if e10 > 0 {
            let pow10 = r_pow_di(10.0, e10);
            sgn * (((x * pow10) * p10).round_ties_even() / pow10) / p10
        } else {
            let pow10 = r_pow_di(10.0, -e10);
            sgn * ((x / pow10).round_ties_even() * pow10)
        }
    } else {
        // |log10(x)| near the limits of a double (fprec's "LARGE or small" branch; never
        // reached by these diagnostics, where I is a ratio of iteration counts, and not tested).
        let do_round = MAX10E as f64 - l10 >= r_pow_di(10.0, -dig);
        let e2 = dig + if e10 > 0 { 1 } else { 2 } - MAX10E;
        let p10 = r_pow_di(10.0, e2);
        let big_p10 = r_pow_di(10.0, e10 - e2);
        let mut y = x * p10 * big_p10;
        if do_round {
            y += 0.5;
        }
        sgn * (y.floor() / p10) / big_p10
    }
}

/// R's `as.integer(x)` for a double: `NA` when x is NaN or beyond the integers.
fn as_integer(x: f64) -> RInt {
    if x.is_nan() || x >= i32::MAX as f64 + 1.0 || x <= i32::MIN as f64 {
        None
    } else {
        Some(x as i32)
    }
}

/// R's integer `+`: `NA` if either is, or on overflow.
fn add_int(a: RInt, b: RInt) -> RInt {
    match (a, b) {
        (Some(a), Some(b)) => a.checked_add(b).filter(|&v| v != i32::MIN),
        _ => None,
    }
}

/// The 2 x 2 x 2 table of the triples (x_t, x_{t+1}, x_{t+2}) and the 2 x 2 table of the pairs.
fn tables(z: &[bool]) -> ([[[f64; 2]; 2]; 2], [[i64; 2]; 2]) {
    let n = z.len();
    let mut t3 = [[[0.0; 2]; 2]; 2];
    for t in 0..n - 2 {
        t3[z[t] as usize][z[t + 1] as usize][z[t + 2] as usize] += 1.0;
    }
    let mut t2 = [[0i64; 2]; 2];
    for t in 0..n - 1 {
        t2[z[t] as usize][z[t + 1] as usize] += 1;
    }
    (t3, t2)
}

/// `nmin` and `phi` of `raftery.diag`.
fn rl_constants(q: f64, r: f64, s: f64) -> (f64, i32) {
    let phi = qnorm_std(0.5 * (1.0 + s));
    let nmin = as_integer(((q * (1.0 - q) * (phi * phi)) / (r * r)).ceil()).unwrap_or(i32::MAX);
    (phi, nmin)
}

/// coda 0.19-4.1's `raftery.diag(x, q, r, s, converge.eps)` for one parameter of one chain:
/// `x` the stored draws (after burn-in and thinning), `thin` the chain's thinning in iterations
/// (coda's `thin(data)`, which sets the steps of the search and the units of M and N).
///
/// The draws are dichotomised at their q-quantile (type 7); the thinning `kthin` (a multiple of
/// `thin`) is the first at which a first-order Markov chain beats a second-order one by BIC; from
/// the transition probabilities alpha and beta of the thinned chain, M = ceiling(log(eps (alpha +
/// beta) / max(alpha, beta)) / log|1 - alpha - beta|) kthin and N = M + ceiling((2 - alpha - beta)
/// alpha beta phi^2 / ((alpha + beta)^3 r^2)) kthin; I = signif(N / Nmin, 3).
pub fn raftery_diag(
    x: &[f64],
    thin: f64,
    q: f64,
    r: f64,
    s: f64,
    eps: f64,
) -> Result<RlRow, RlError> {
    let (phi, nmin) = rl_constants(q, r, s);
    let niter = x.len();
    if nmin as i64 > niter as i64 {
        return Err(RlError::TooShort { nmin, niter });
    }
    let quant = quantile7(x, q);
    let dichot: Vec<bool> = x.iter().map(|&v| v <= quant).collect();
    let mut kthin = 0.0;
    let mut bic = 1.0;
    let mut testres: Vec<bool> = Vec::new();
    while bic >= 0.0 {
        kthin += thin;
        // window.mcmc(dichot, thin = kthin): every (kthin %/% thin)-th draw from the first
        let step = (kthin / thin).floor() as usize;
        testres = dichot.iter().step_by(step).copied().collect();
        let newdim = testres.len();
        if newdim < 3 {
            return Err(RlError::Exhausted {
                kthin,
                left: newdim,
            });
        }
        let (tt, _) = tables(&testres);
        let mut g2 = 0.0;
        for i1 in 0..2 {
            for i2 in 0..2 {
                for i3 in 0..2 {
                    let v = tt[i1][i2][i3];
                    if v != 0.0 {
                        let fitted = ((tt[i1][i2][0] + tt[i1][i2][1])
                            * (tt[0][i2][i3] + tt[1][i2][i3]))
                            / (tt[0][i2][0] + tt[1][i2][0] + tt[0][i2][1] + tt[1][i2][1]);
                        g2 += v * (v / fitted).ln() * 2.0;
                    }
                }
            }
        }
        bic = g2 - ((newdim - 2) as f64).ln() * 2.0;
    }
    let (_, ft) = tables(&testres);
    let alpha = ft[0][1] as f64 / (ft[0][0] + ft[0][1]) as f64;
    let beta = ft[1][0] as f64 / (ft[1][0] + ft[1][1]) as f64;
    // R's max(alpha, beta): NaN if either is
    let mx = if alpha.is_nan() || beta.is_nan() {
        f64::NAN
    } else {
        alpha.max(beta)
    };
    let tempburn = ((eps * (alpha + beta)) / mx).ln() / (1.0 - alpha - beta).abs().ln();
    let nburn = as_integer(tempburn.ceil() * kthin);
    let tempprec = ((2.0 - alpha - beta) * alpha * beta * (phi * phi))
        / (crate::mortcast::r_pow(alpha + beta, 3.0) * (r * r));
    let nkeep = as_integer(tempprec.ceil() * kthin);
    let total = add_int(nburn, nkeep);
    let iratio = total.map(|t| signif(t as f64 / nmin as f64, 3));
    Ok(RlRow {
        m: nburn,
        n: add_int(nkeep, nburn),
        nmin,
        i: iratio,
        kthin,
    })
}

/// The settings of `e0.diagnose`'s Raftery-Lewis runs (bayesTFR's: q = 0.025 and 0.975,
/// r = 0.0125, s = 0.95, converge.eps = 0.001), and lifex's fix of bayesTFR issue #15.
#[derive(Clone, Debug, PartialEq)]
pub struct RafteryOptions {
    pub q: [f64; 2],
    pub r: f64,
    pub s: f64,
    pub converge_eps: f64,
    /// Drop the parameters constant in any chain from every chain, and report short chains as
    /// [`DiagnoseError::TooShort`] (bayesTFR issue #15).  Default false: R's behaviour.
    pub fix_bayestfr_15: bool,
}

impl Default for RafteryOptions {
    fn default() -> Self {
        RafteryOptions {
            q: [0.025, 0.975],
            r: 0.0125,
            s: 0.95,
            converge_eps: 0.001,
            fix_bayestfr_15: false,
        }
    }
}

#[derive(Debug, Error, Clone, PartialEq)]
pub enum DiagnoseError {
    #[error("0 number of iterations. Check the value of burnin.")]
    NoIterations,
    #[error("Value of thin is too high ({thin}) given the total number of iterations ({iter}).")]
    ThinTooHigh { thin: u64, iter: u64 },
    #[error("Burnin is larger than the data size.")]
    BurninTooLarge,
    #[error("the chains have no stored draws, or fewer than two")]
    Empty,
    #[error("Different start, end or thin values in each chain")]
    DifferentMcpar,
    /// bayesTFR issue #15: a parameter constant in some chains only.
    #[error("Different number of variables in each chain")]
    DifferentVariables,
    #[error("Different variable names in each chain")]
    DifferentNames,
    /// R's "Problem in e0.raftery.diag": the chains are shorter than the method's minimum, or a
    /// chain has a single non-constant parameter left.
    #[error("Problem in e0.raftery.diag")]
    Problem,
    /// The same, reported with its reason (with [`RafteryOptions::fix_bayestfr_15`]).
    #[error(
        "the chains have {niter} draws after burn-in and thinning, fewer than the Raftery-Lewis \
         minimum of {nmin} for q = 0.025, r = 0.0125, s = 0.95 (bayesTFR issue #15)"
    )]
    TooShort { nmin: i32, niter: usize },
    #[error("{0}")]
    Rl(RlError),
    #[error("{0}")]
    Shape(String),
}

impl DiagnoseError {
    /// The note MDMx's `R/bayeslife_forecast.R` records when it catches this error (and then
    /// counts the check as not met), or `None` for the errors it lets stop the run.
    pub fn mdmx_note(&self) -> Option<&'static str> {
        match self {
            DiagnoseError::DifferentVariables => Some("a parameter is constant within a chain"),
            DiagnoseError::Problem | DiagnoseError::TooShort { .. } => {
                Some("Raftery-Lewis could not be computed (too few draws)")
            }
            _ => None,
        }
    }
}

/// One parameter's results.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamDiagnosis {
    /// bayesLife's name (`Triangle_1`, ..., `omega`; `Triangle.c_1_c<code>`, ..., `z.c_c<code>`).
    pub name: String,
    /// Per chain (of those kept), per quantile: `raftery.diag`'s row as R returns it.
    pub rows: Vec<[RlRow; 2]>,
    /// Per chain, per quantile: M and N with R's `NA` replaced by the chain's largest value of
    /// that column over the block's parameters (-Inf when all are `NA`), as `tfr.raftery.diag`
    /// does before taking medians.
    pub m: Vec<[f64; 2]>,
    pub n: Vec<[f64; 2]>,
    /// The median over chains of N, per quantile, rounded (`Nmedian`).
    pub n_median: [f64; 2],
    /// The median over chains of M, per quantile, rounded (`burnin`).
    pub burnin_median: [f64; 2],
}

/// `e0.diagnose`'s result.
#[derive(Clone, Debug, PartialEq)]
pub struct E0Diagnosis {
    pub world: Vec<ParamDiagnosis>,
    /// Every population's parameters, population by population.
    pub countries: Vec<ParamDiagnosis>,
    /// `Nmedian` of the populations' parameters: per kind (`Triangle.c_1`, ..., `z.c`), the
    /// largest median over populations, per quantile.
    pub country_n_median: Vec<(String, [f64; 2])>,
    /// The parameters not converged, with the iterations they need in all and the iterations
    /// still to run (`process.not.converged.parameters`).
    pub not_converged: Vec<(String, f64, f64)>,
    /// `iter.needed`: the largest number of iterations still to run (0 when none).
    pub iter_needed: f64,
    /// `status["green"]`.
    pub green: bool,
    /// The iterations after burn-in, summed over chains (`iter.total`).
    pub iter_total: u64,
    /// `use.nr.traj`: floor(iter.total / thin).
    pub use_nr_traj: u64,
    /// With [`RafteryOptions::fix_bayestfr_15`]: the parameters dropped because they were constant
    /// in some chain.
    pub constant: Vec<String>,
}

/// The stored draws of one chain as bayesLife keeps them: `thin` (its `mcmc$thin`),
/// `length` (`mcmc$length`) and `finished.iter`.
fn chain_meta(d: &Draws) -> Result<(u64, usize, u64), DiagnoseError> {
    let n = d.iters.len();
    if n < 2 {
        return Err(DiagnoseError::Empty);
    }
    let thin = if n >= 3 {
        d.iters[2] - d.iters[1]
    } else {
        d.iters[1] - d.iters[0]
    };
    Ok((thin.max(1), n, *d.iters.last().unwrap()))
}

/// R's `seq(1, to, by = by)` then `unique(round(...))`: bayesTFR's thinning index (1-based).
fn thinning_index(to: f64, by: f64) -> Result<Vec<usize>, DiagnoseError> {
    let from = 1.0;
    let del = to - from;
    if del < 0.0 {
        return Err(DiagnoseError::BurninTooLarge);
    }
    let dd = del.abs() / to.abs().max(from.abs());
    let vals: Vec<f64> = if dd < 100.0 * f64::EPSILON {
        vec![from]
    } else {
        let n = (del / by + 1e-10) as i64;
        (0..=n).map(|i| (from + i as f64 * by).min(to)).collect()
    };
    let mut out: Vec<usize> = Vec::with_capacity(vals.len());
    for v in vals {
        let r = v.round_ties_even() as usize;
        if !out.contains(&r) {
            out.push(r);
        }
    }
    Ok(out)
}

/// The draws of each chain after burn-in and thinning (`coda.mcmc` with `burn.and.thin`), and
/// the thinning that coda then sees.
fn burned_and_thinned(
    chains: &[&Draws],
    burnin: u64,
    thin: u64,
) -> Result<(Vec<Vec<usize>>, f64), DiagnoseError> {
    let mut rows = Vec::with_capacity(chains.len());
    let mut coda_thin = 0.0;
    let mut mcpar: Option<(f64, f64, f64)> = None;
    for d in chains {
        let (sthin, length, finished) = chain_meta(d)?;
        // get.thinned.burnin
        let th_burnin = if burnin == 0 {
            0
        } else if sthin == 1 {
            burnin as usize
        } else {
            1 + if burnin >= sthin {
                (burnin / sthin) as usize
            } else {
                0
            }
        };
        if th_burnin > length {
            return Err(DiagnoseError::BurninTooLarge);
        }
        let kept: Vec<usize> = if thin > sthin {
            thinning_index((length - th_burnin) as f64, thin as f64 / sthin as f64)?
                .into_iter()
                .map(|i| th_burnin + i - 1)
                .collect()
        } else {
            (th_burnin..length).collect()
        };
        let t = thin.max(sthin) as f64;
        // mcmc(values, end = finished.iter, thin): start = end - (niter - 1) thin
        let niter = kept.len() as f64;
        let end = finished as f64;
        let start = end - (niter - 1.0) * t;
        let par = (start, end, t);
        if mcpar.is_some_and(|p| p != par) {
            return Err(DiagnoseError::DifferentMcpar);
        }
        mcpar = Some(par);
        coda_thin = t;
        rows.push(kept);
    }
    Ok((rows, coda_thin))
}

/// R's `median()`.
fn median_r(x: &[f64]) -> f64 {
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    if n % 2 == 1 {
        s[n / 2]
    } else {
        mean_r(&s[n / 2 - 1..=n / 2])
    }
}

/// One block of `tfr.raftery.diag` (the world parameters, or one population's): the series of
/// each chain (`series[chain][param]`), their names; returns the parameters' results.
fn rl_block(
    series: Vec<Vec<Vec<f64>>>,
    names: &[String],
    coda_thin: f64,
    opts: &RafteryOptions,
    constant: &mut Vec<String>,
) -> Result<Vec<ParamDiagnosis>, DiagnoseError> {
    let is_const = |v: &[f64]| v.iter().all(|&x| x == v[0]);
    // rm.const.pars: the chains kept, and the parameters kept in them
    let (chains, params): (Vec<&Vec<Vec<f64>>>, Vec<usize>) = if opts.fix_bayestfr_15 {
        let drop: Vec<bool> = (0..names.len())
            .map(|p| series.iter().any(|ch| is_const(&ch[p])))
            .collect();
        for (p, &d) in drop.iter().enumerate() {
            if d {
                constant.push(names[p].clone());
            }
        }
        let keep: Vec<usize> = (0..names.len()).filter(|&p| !drop[p]).collect();
        if keep.is_empty() {
            return Ok(Vec::new());
        }
        (series.iter().collect(), keep)
    } else {
        let mut chains = Vec::new();
        let mut kept: Vec<Vec<usize>> = Vec::new();
        for ch in &series {
            let keep: Vec<usize> = (0..names.len()).filter(|&p| !is_const(&ch[p])).collect();
            // a chain with nothing left is dropped from the list
            if !keep.is_empty() {
                chains.push(ch);
                kept.push(keep);
            }
        }
        if kept.is_empty() {
            return Err(DiagnoseError::Problem);
        }
        // mcmc.list(): the same number of variables, then the same names, in every chain
        if kept.iter().any(|k| k.len() != kept[0].len()) {
            return Err(DiagnoseError::DifferentVariables);
        }
        if kept.iter().any(|k| *k != kept[0]) {
            return Err(DiagnoseError::DifferentNames);
        }
        if kept[0].len() == 1 {
            // coda then loses the parameter's name, and tfr.raftery.diag gives up
            return Err(DiagnoseError::Problem);
        }
        (chains, kept.swap_remove(0))
    };
    let nch = chains.len();
    let blank = RlRow {
        m: None,
        n: None,
        nmin: 0,
        i: None,
        kthin: 0.0,
    };
    let mut rows = vec![vec![[blank; 2]; nch]; params.len()];
    let mut mfill = vec![vec![[0.0; 2]; nch]; params.len()];
    let mut nfill = vec![vec![[0.0; 2]; nch]; params.len()];
    for (qi, &q) in opts.q.iter().enumerate() {
        for (ci, ch) in chains.iter().enumerate() {
            for (j, &p) in params.iter().enumerate() {
                rows[j][ci][qi] =
                    match raftery_diag(&ch[p], coda_thin, q, opts.r, opts.s, opts.converge_eps) {
                        Ok(r) => r,
                        Err(RlError::TooShort { nmin, niter }) => {
                            return Err(if opts.fix_bayestfr_15 {
                                DiagnoseError::TooShort { nmin, niter }
                            } else {
                                DiagnoseError::Problem
                            });
                        }
                        Err(e) => return Err(DiagnoseError::Rl(e)),
                    };
            }
            // NA in M or N: the chain's largest value of that column (max(..., na.rm = TRUE))
            let col_max = |get: &dyn Fn(&RlRow) -> RInt| {
                (0..params.len())
                    .filter_map(|j| get(&rows[j][ci][qi]))
                    .map(f64::from)
                    .fold(f64::NEG_INFINITY, f64::max)
            };
            let mmax = col_max(&|r| r.m);
            let nmax = col_max(&|r| r.n);
            for j in 0..params.len() {
                let r = &rows[j][ci][qi];
                mfill[j][ci][qi] = r.m.map(f64::from).unwrap_or(mmax);
                nfill[j][ci][qi] = r.n.map(f64::from).unwrap_or(nmax);
            }
        }
    }
    let mut out = Vec::with_capacity(params.len());
    for (j, &p) in params.iter().enumerate() {
        let mut n_median = [0.0; 2];
        let mut burnin_median = [0.0; 2];
        for qi in 0..2 {
            let ns: Vec<f64> = nfill[j].iter().map(|r| r[qi]).collect();
            let ms: Vec<f64> = mfill[j].iter().map(|r| r[qi]).collect();
            n_median[qi] = median_r(&ns).round_ties_even();
            burnin_median[qi] = median_r(&ms).round_ties_even();
        }
        out.push(ParamDiagnosis {
            name: names[p].clone(),
            rows: rows[j].clone(),
            m: mfill[j].clone(),
            n: nfill[j].clone(),
            n_median,
            burnin_median,
        });
    }
    Ok(out)
}

/// The draws each chain gives the diagnosis after the burn-in and thinning, as [`e0_diagnose`]
/// takes them, and Raftery-Lewis's minimum for `opts`' quantiles (600 with bayesLife's q, r and
/// s): what a message about a failed diagnosis can tell the user.  `None` when the burn-in and
/// thinning themselves are refused (the diagnosis's own error says why).
pub fn draws_available(
    chains: &[&Draws],
    burnin: u64,
    thin: u64,
    opts: &RafteryOptions,
) -> Option<(Vec<usize>, i32)> {
    let (rows, _) = burned_and_thinned(chains, burnin, thin).ok()?;
    let nmin = opts
        .q
        .iter()
        .map(|&q| rl_constants(q, opts.r, opts.s).1)
        .max()
        .unwrap_or(0);
    Some((rows.iter().map(Vec::len).collect(), nmin))
}

/// bayesLife 5.3-1's `e0.diagnose(sim.dir, thin, burnin, express = FALSE)` on lifex's chains
/// (bayesTFR 7.4-5's `.do.diagnose` and `tfr.raftery.diag`): `burnin` and `thin` in iterations,
/// as MDMx passes them (`cfg$burnin`, `cfg$diag_thin`).  The chains' stored draws are read as
/// bayesLife stores them: the first at iteration 1, then every `thin`-th iteration.
///
/// The world parameters come in [`WORLD_NAMES`] order and each population's in
/// [`COUNTRY_NAMES`] order; `codes` gives the populations' codes for their names.
pub fn e0_diagnose(
    chains: &[&Draws],
    codes: &[i64],
    burnin: u64,
    thin: u64,
    opts: &RafteryOptions,
) -> Result<E0Diagnosis, DiagnoseError> {
    if chains.is_empty() {
        return Err(DiagnoseError::Empty);
    }
    // get.total.iterations
    let mut iter: i64 = 0;
    for d in chains {
        let (_, _, finished) = chain_meta(d)?;
        iter += finished as i64 - burnin as i64;
    }
    if iter <= 0 {
        return Err(DiagnoseError::NoIterations);
    }
    let iter = iter as u64;
    if (iter as f64) / (thin as f64) < 1.0 {
        return Err(DiagnoseError::ThinTooHigh { thin, iter });
    }
    let (rows, coda_thin) = burned_and_thinned(chains, burnin, thin)?;
    let n_c = chains[0].n_countries;
    if chains.iter().any(|d| d.n_countries != n_c) || codes.len() != n_c {
        return Err(DiagnoseError::Shape(format!(
            "{} population codes for chains of {n_c} populations",
            codes.len()
        )));
    }
    let mut constant = Vec::new();
    // the world parameters
    let wnames: Vec<String> = WORLD_NAMES.iter().map(|s| s.to_string()).collect();
    let series: Vec<Vec<Vec<f64>>> = chains
        .iter()
        .zip(&rows)
        .map(|(d, r)| {
            (0..WORLD_NAMES.len())
                .map(|p| r.iter().map(|&k| d.world[k][p]).collect())
                .collect()
        })
        .collect();
    let world = rl_block(series, &wnames, coda_thin, opts, &mut constant)?;
    // each population's parameters
    let mut countries = Vec::new();
    for (c, code) in codes.iter().enumerate() {
        let names: Vec<String> = COUNTRY_NAMES
            .iter()
            .map(|n| {
                // Triangle.c_1 -> Triangle.c_1_c<code>; k.c -> k.c_c<code>
                format!("{n}_c{code}")
            })
            .collect();
        let series: Vec<Vec<Vec<f64>>> = chains
            .iter()
            .zip(&rows)
            .map(|(d, r)| {
                (0..COUNTRY_NAMES.len())
                    .map(|p| r.iter().map(|&k| d.countries[k * n_c + c][p]).collect())
                    .collect()
            })
            .collect();
        countries.extend(rl_block(series, &names, coda_thin, opts, &mut constant)?);
    }
    // Nmedian of the populations: the largest median over populations, per kind
    let mut country_n_median: Vec<(String, [f64; 2])> = Vec::new();
    for kind in COUNTRY_NAMES {
        let prefix = format!("{kind}_c");
        let vals: Vec<&ParamDiagnosis> = countries
            .iter()
            .filter(|p| p.name.starts_with(&prefix))
            .collect();
        if vals.is_empty() {
            continue;
        }
        let mut m = [f64::NEG_INFINITY; 2];
        for p in vals {
            for qi in 0..2 {
                m[qi] = m[qi].max(p.n_median[qi]);
            }
        }
        country_n_median.push((kind.to_string(), m));
    }
    // process.not.converged.parameters, on the world block and then the populations' block
    let mut not_converged = Vec::new();
    let world_n: Vec<(String, [f64; 2])> =
        world.iter().map(|p| (p.name.clone(), p.n_median)).collect();
    for (name, nm) in world_n.iter().chain(country_n_median.iter()) {
        let mx = nm[0].max(nm[1]);
        if mx - iter as f64 > 0.0 {
            let total = 0.0f64.max(nm[0]).max(nm[1]);
            not_converged.push((name.clone(), total, (total - iter as f64).max(0.0)));
        }
    }
    let iter_needed = not_converged
        .iter()
        .map(|x| x.2)
        .fold(0.0f64, |a, b| if b > a { b } else { a });
    Ok(E0Diagnosis {
        world,
        countries,
        country_n_median,
        green: iter_needed <= 0.0,
        not_converged,
        iter_needed,
        iter_total: iter,
        use_nr_traj: iter / thin,
        constant,
    })
}
