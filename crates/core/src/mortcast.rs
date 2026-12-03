//! MortCast 2.8-0's coherent rotated Lee-Carter projection, as MDMx calls it
//! (`R/mortcast_schedules.R`): `lileecarter.estimate()` and `mortcast()` with its defaults.
//!
//! * [`leecarter_estimate`]: `leecarter.estimate()` (`R/LC.R`) with `ax.smooth = FALSE` and
//!   `bx.postprocess = TRUE` (its defaults): a_x the mean log rate over the chosen periods, k_t
//!   the column sums of the log rates less the sum of a_x, b_x by least squares and then
//!   `.finish.bx()` (no b_x below zero, summing to 1).
//! * [`lileecarter_estimate`]: Li and Lee (2005), the sexes sharing the mean of their b_x, with
//!   the ultimate b_x of Li, Lee and Gerland (2013) ([`ultimate_bx`]).
//! * [`rotate_leecarter`]: `rotate.leecarter()`, b_x moving to the ultimate b_x as e0 rises from
//!   80 to 102.
//! * [`mortcast`]: `mortcast(e0m, e0f, lc.pars, rotate)`, with the C functions `LC` and
//!   `LCEoKtC`: for each year and sex, the k whose schedule exp(a_x + B_x(t) k) has the target e0
//!   in MortCast's own life table ([`crate::lifetable`]), by bisection to within 0.01 years; the
//!   male rates at the oldest ages kept at least the female ones when male e0 is below female.
//!
//! The defaults are MortCast's.  The behaviours reported to MortCast's maintainers:
//! * MortCast issue #6 (<https://github.com/PPgp/MortCast/issues/6>, documentation): a_x's
//!   default is the mean over every period given ([`AxIndex::All`]); MDMx uses the last period
//!   ([`AxIndex::Last`]); and e0 is met in MortCast's own life table, to 0.01 years.
//! * MortCast issue #7 (<https://github.com/PPgp/MortCast/issues/7>): a target beyond the e0 that
//!   the schedule can reach gives the schedule at the bound, silently.  By default lifex does the
//!   same ([`UnreachableTarget::Ceiling`]); [`UnreachableTarget::Report`] returns the shortfall per
//!   year and sex, and [`UnreachableTarget::Error`] refuses (MDMx's BL-22).
//! * MortCast issue #9 (<https://github.com/PPgp/MortCast/issues/9>): a zero, negative or missing
//!   rate makes R stop inside `.finish.bx()` with "missing value where TRUE/FALSE needed".
//!   lifex refuses the same inputs, with an error that names the cell.
//!
//! Arithmetic follows R's, operation by operation; nothing is fused (see [`crate::lifetable`]).

use crate::diagnostics::mean_r;
use crate::lifetable::{A0Rule, Columns, Sex, life_table_for_lc, sum_c};
use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum MortcastError {
    #[error("mx must be a matrix (age x time) of at least two columns")]
    TooFewPeriods,
    #[error(
        "{sex}mx at age {age}, period {period} (column {col}) is {value}: Lee-Carter needs positive, \
         non-missing rates (R stops with \"missing value where TRUE/FALSE needed\"; MortCast issue #9)",
        col = period + 1
    )]
    Rate {
        sex: String,
        age: i32,
        period: usize,
        value: f64,
    },
    #[error(
        "b_x is undefined at age {age} (k_t is zero in every period or not finite); R stops in \
         .finish.bx() with \"missing value where TRUE/FALSE needed\""
    )]
    BxUndefined { age: i32 },
    #[error("{0}")]
    Shape(String),
    #[error("ultimate.bx needs the ages 15 and 60, and an age above 60")]
    UltimateAges,
    #[error(
        "rotate.leecarter: the mean e0 {e0} of period {period} is outside [0, 9999) \
         (R stops with \"replacement has length zero\")"
    )]
    RotationE0 { period: usize, e0: f64 },
    #[error(
        "{sex} e0 {target} of period {period}: the bisection on k cannot get within 0.01 years \
         (k in [{kl}, {ku}] cannot be split further; R would not return)"
    )]
    BisectionStalled {
        sex: &'static str,
        period: usize,
        target: f64,
        kl: f64,
        ku: f64,
    },
    #[error(
        "{sex} e0 {target} of period {period} cannot be reached: the schedule at the bound of k has \
         e0 {reached} (MortCast issue #7)"
    )]
    Unreachable {
        sex: &'static str,
        period: usize,
        target: f64,
        reached: f64,
    },
}

/// The periods whose log rates a_x averages (`ax.index`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum AxIndex {
    /// Every period (MortCast's default, `ax.index = NULL`).
    #[default]
    All,
    /// The last period (`ax.index = ncol(mx)`, MDMx's choice).
    Last,
    /// These periods (0-based columns).
    Periods(Vec<usize>),
}

/// The rates of one sex: ages x periods, by columns as R stores a matrix
/// (`values[t * ages.len() + x]`).
#[derive(Clone, Debug, PartialEq)]
pub struct RateMatrix {
    /// The first age of each group (the matrix's row names).
    pub ages: Vec<i32>,
    pub values: Vec<f64>,
}

impl RateMatrix {
    pub fn n_ages(&self) -> usize {
        self.ages.len()
    }
    pub fn n_periods(&self) -> usize {
        if self.ages.is_empty() {
            0
        } else {
            self.values.len() / self.ages.len()
        }
    }
}

/// `leecarter.estimate()`'s value.
#[derive(Clone, Debug, PartialEq)]
pub struct LeeCarter {
    pub ax: Vec<f64>,
    pub bx: Vec<f64>,
    pub kt: Vec<f64>,
}

/// R's `sum()` of doubles on Apple Silicon (`rsum`: a `long double`, which is a `double` there,
/// accumulated from the first).
fn rsum(x: impl IntoIterator<Item = f64>) -> f64 {
    let mut s = 0.0;
    for v in x {
        s += v;
    }
    s
}

/// `leecarter.estimate(mx, ax.index, ax.smooth = FALSE, bx.postprocess = TRUE)`.
///
/// Every rate must be finite and positive: R refuses any other (MortCast issue #9), here with
/// [`MortcastError::Rate`] naming the first such cell (by columns).  `ax.smooth` is not ported.
pub fn leecarter_estimate(mx: &RateMatrix, ax_index: &AxIndex) -> Result<LeeCarter, MortcastError> {
    let na = mx.n_ages();
    let nt = mx.n_periods();
    if na == 0 || nt < 2 || mx.values.len() != na * nt {
        return Err(MortcastError::TooFewPeriods);
    }
    if na < 2 {
        return Err(MortcastError::Shape(
            "leecarter.estimate needs at least two age groups".into(),
        ));
    }
    for (i, &v) in mx.values.iter().enumerate() {
        if !(v.is_finite() && v > 0.0) {
            return Err(MortcastError::Rate {
                sex: String::new(),
                age: mx.ages[i % na],
                period: i / na,
                value: v,
            });
        }
    }
    let lmx: Vec<f64> = mx.values.iter().map(|v| v.ln()).collect();
    let idx: Vec<usize> = match ax_index {
        AxIndex::All => (0..nt).collect(),
        AxIndex::Last => vec![nt - 1],
        AxIndex::Periods(p) => {
            if p.is_empty() || p.iter().any(|&j| j >= nt) {
                return Err(MortcastError::Shape(format!(
                    "ax.index {p:?} is outside the {nt} periods"
                )));
            }
            p.clone()
        }
    };
    // apply(lmx[, ax.index], 1, sum, na.rm = TRUE) / length(ax.index)
    let ax: Vec<f64> = (0..na)
        .map(|x| rsum(idx.iter().map(|&j| lmx[j * na + x])) / idx.len() as f64)
        .collect();
    let sum_ax = rsum(ax.iter().copied());
    let kt: Vec<f64> = (0..nt)
        .map(|j| rsum(lmx[j * na..(j + 1) * na].iter().copied()) - sum_ax)
        .collect();
    // bx.estimate
    let x2 = rsum(kt.iter().map(|k| k * k));
    let mut bx: Vec<f64> = (0..na)
        .map(|x| rsum((0..nt).map(|j| (lmx[j * na + x] - ax[x]) * kt[j])) / x2)
        .collect();
    finish_bx(&mut bx, &mx.ages)?;
    Ok(LeeCarter { ax, bx, kt })
}

/// `.finish.bx()`: a first b_x at or below zero becomes zero; any other at or below zero (then
/// below zero) half the one before, all at once, until none is negative; a zero takes the value
/// before it (from the oldest age down); then b_x is scaled to sum to 1.  R stops at the first
/// NaN its `==` meets ([`MortcastError::BxUndefined`]).
pub fn finish_bx(bx: &mut [f64], ages: &[i32]) -> Result<(), MortcastError> {
    let n = bx.len();
    let mut neg: Vec<usize> = (0..n).filter(|&i| bx[i] <= 0.0).collect();
    if neg.first() == Some(&0) {
        bx[0] = 0.0;
        neg.remove(0);
    }
    while !neg.is_empty() {
        let vals: Vec<f64> = neg.iter().map(|&i| 0.5 * bx[i - 1]).collect();
        for (&i, v) in neg.iter().zip(vals) {
            bx[i] = v;
        }
        neg = (0..n).filter(|&i| bx[i] < 0.0).collect();
    }
    for j in (1..n).rev() {
        if bx[j].is_nan() {
            return Err(MortcastError::BxUndefined { age: ages[j] });
        }
        if bx[j] == 0.0 {
            bx[j] = bx[j - 1];
        }
    }
    if bx[0].is_nan() {
        return Err(MortcastError::BxUndefined { age: ages[0] });
    }
    let s = rsum(bx.iter().copied());
    for v in bx.iter_mut() {
        *v /= s;
    }
    Ok(())
}

/// One sex's part of `lileecarter.estimate()`'s value.
#[derive(Clone, Debug, PartialEq)]
pub struct SexLeeCarter {
    pub ax: Vec<f64>,
    pub kt: Vec<f64>,
    /// The sex's own b_x (`sex.bx`).
    pub sex_bx: Vec<f64>,
}

/// `lileecarter.estimate()`'s value.
#[derive(Clone, Debug, PartialEq)]
pub struct CoherentLeeCarter {
    /// The coherent b_x: the mean of the sexes' b_x.
    pub bx: Vec<f64>,
    pub ultimate_bx: Vec<f64>,
    pub ages: Vec<i32>,
    /// The width of the age groups, `ages[3] - ages[2]` (1: single years; otherwise abridged).
    pub nx: i32,
    pub female: SexLeeCarter,
    pub male: SexLeeCarter,
}

/// `lileecarter.estimate(mxM, mxF, ax.index = ...)`: each sex by [`leecarter_estimate`] (male
/// first), the coherent b_x their mean, and its ultimate b_x.  Both sexes must have the same ages
/// and periods.
pub fn lileecarter_estimate(
    male: &RateMatrix,
    female: &RateMatrix,
    ax_index: &AxIndex,
) -> Result<CoherentLeeCarter, MortcastError> {
    let with_sex = |e: MortcastError, s: &str| match e {
        MortcastError::Rate {
            age, period, value, ..
        } => MortcastError::Rate {
            sex: format!("{s} "),
            age,
            period,
            value,
        },
        e => e,
    };
    let lm = leecarter_estimate(male, ax_index).map_err(|e| with_sex(e, "male"))?;
    let lf = leecarter_estimate(female, ax_index).map_err(|e| with_sex(e, "female"))?;
    if lf.ax.len() != lm.ax.len() || lf.kt.len() != lm.kt.len() {
        return Err(MortcastError::Shape(
            "Mismatch in dimensions of male and female mortality. Check the mxM and mxF arguments."
                .into(),
        ));
    }
    if male.ages != female.ages {
        return Err(MortcastError::Shape(
            "the male and female rates have different ages".into(),
        ));
    }
    let ages = female.ages.clone();
    if ages.len() < 4 {
        return Err(MortcastError::Shape(
            "at least four age groups are needed".into(),
        ));
    }
    let bx: Vec<f64> = lm
        .bx
        .iter()
        .zip(&lf.bx)
        .map(|(m, f)| (m + f) / 2.0)
        .collect();
    let ultimate_bx = ultimate_bx(&bx, &ages)?;
    let nx = ages[3] - ages[2];
    Ok(CoherentLeeCarter {
        female: SexLeeCarter {
            ax: lf.ax,
            kt: lf.kt,
            sex_bx: lf.bx,
        },
        male: SexLeeCarter {
            ax: lm.ax,
            kt: lm.kt,
            sex_bx: lm.bx,
        },
        bx,
        ultimate_bx,
        ages,
        nx,
    })
}

/// `ultimate.bx()` (Li, Lee and Gerland 2013): b_x up to age 60 set to its mean over ages 15-60,
/// b_x above 60 scaled so that the first of them equals that mean, then the whole scaled to sum
/// to 1.
pub fn ultimate_bx(bx: &[f64], ages: &[i32]) -> Result<Vec<f64>, MortcastError> {
    let i15 = ages.iter().position(|&a| a == 15);
    let i60 = ages.iter().position(|&a| a == 60);
    let (Some(i15), Some(i60)) = (i15, i60) else {
        return Err(MortcastError::UltimateAges);
    };
    if i60 + 1 >= bx.len() || i15 > i60 {
        return Err(MortcastError::UltimateAges);
    }
    let mut bux = bx.to_vec();
    let m = mean_r(&bux[i15..=i60]);
    for v in &mut bux[..=i60] {
        *v = m;
    }
    let f = bux[i60] / bux[i60 + 1];
    for v in &mut bux[i60 + 1..] {
        *v *= f;
    }
    let s = rsum(bux.iter().copied());
    for v in &mut bux {
        *v /= s;
    }
    Ok(bux)
}

/// The rotation's settings (`rotate.leecarter(e0l, e0u, p)`); `mortcast()` always uses
/// MortCast's defaults, 80, 102 and 0.5 (MortCast issue #7 suggests passing them).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rotation {
    pub e0l: f64,
    pub e0u: f64,
    pub p: f64,
}

impl Default for Rotation {
    fn default() -> Self {
        Rotation {
            e0l: 80.0,
            e0u: 102.0,
            p: 0.5,
        }
    }
}

/// R's `x ^ y` (`R_POW`, then `R_pow` in `arithmetic.c`): x * x for y = 2, 1 for x = 1 or
/// y = 0, the system's `pow` otherwise.
pub fn r_pow(x: f64, y: f64) -> f64 {
    if y == 2.0 {
        return x * x;
    }
    if x == 1.0 || y == 0.0 {
        return 1.0;
    }
    if x == 0.0 {
        return if y > 0.0 {
            0.0
        } else if y < 0.0 {
            f64::INFINITY
        } else {
            y
        };
    }
    // black_box keeps the call to the system's pow, as R makes it: with a constant exponent of
    // 0.5 the compiler may otherwise replace it by a square root.
    x.powf(std::hint::black_box(y))
}

/// `rotate.leecarter(bx, ultimate.bx, e0, e0l, e0u, p)`: B_x(t), ages x periods by columns.  For
/// e0 in [0, e0l) b_x; in [e0l, e0u) (1 - w) b_x + w b^u_x with
/// w = (0.5 (1 + sin(pi/2 (2 (e0 - e0l)/(e0u - e0l) - 1))))^p; in [e0u, 9999) b^u_x.
pub fn rotate_leecarter(
    bx: &[f64],
    ultimate_bx: &[f64],
    e0: &[f64],
    rot: &Rotation,
) -> Result<Vec<f64>, MortcastError> {
    if !(0.0 < rot.e0l && rot.e0l < rot.e0u && rot.e0u < 9999.0) {
        return Err(MortcastError::Shape(format!(
            "rotate.leecarter: e0l {} and e0u {} must satisfy 0 < e0l < e0u < 9999",
            rot.e0l, rot.e0u
        )));
    }
    let na = bx.len();
    let mut out = Vec::with_capacity(na * e0.len());
    let half_pi = std::f64::consts::PI / 2.0;
    for (t, &e) in e0.iter().enumerate() {
        let wt = (e - rot.e0l) / (rot.e0u - rot.e0l);
        let wst = r_pow(0.5 * (1.0 + (half_pi * (2.0 * wt - 1.0)).sin()), rot.p);
        if (0.0..rot.e0l).contains(&e) {
            out.extend_from_slice(bx);
        } else if (rot.e0l..rot.e0u).contains(&e) {
            out.extend(
                bx.iter()
                    .zip(ultimate_bx)
                    .map(|(b, u)| (1.0 - wst) * b + wst * u),
            );
        } else if (rot.e0u..9999.0).contains(&e) {
            out.extend_from_slice(ultimate_bx);
        } else {
            return Err(MortcastError::RotationE0 { period: t, e0: e });
        }
    }
    Ok(out)
}

/// R's `pmin`/`pmax` of two numbers: NaN when either is (C's fmin would drop it).
fn pmin(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}
fn pmax(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

/// The bounds of k for one sex (`.kranges()`), per period: `kl` gives the highest mortality
/// (the highest log rate reaches 0), `ku` the lowest (the lowest log rate reaches
/// floor(min(-12, min a_x - 0.1))); each limited by log(`DBL_MAX`) and log(`DBL_MIN`).
pub fn kranges(bxt: &[f64], ax: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let na = ax.len();
    let npred = bxt.len() / na;
    let machine_max = f64::MAX.ln();
    let machine_min = f64::MIN_POSITIVE.ln();
    let ax_max = ax.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let ax_min = ax.iter().copied().fold(f64::INFINITY, f64::min);
    let this_lmin = (-12.0f64).min(ax_min - 0.1).floor();
    let mut kl = Vec::with_capacity(npred);
    let mut ku = Vec::with_capacity(npred);
    for t in 0..npred {
        let col = &bxt[t * na..(t + 1) * na];
        // min(x[x > 0]) and max(x[x > 0]); Inf and -Inf when no b_x is positive, as in R.
        let bmin = col
            .iter()
            .copied()
            .filter(|&b| b > 0.0)
            .fold(f64::INFINITY, f64::min);
        let bmax = col
            .iter()
            .copied()
            .filter(|&b| b > 0.0)
            .fold(f64::NEG_INFINITY, f64::max);
        kl.push(pmin((0.0 - ax_max) / bmax, machine_max));
        ku.push(pmax((this_lmin - ax_min) / bmin, machine_min));
    }
    (kl, ku)
}

/// What to do when a target e0 cannot be reached (MortCast issue #7).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum UnreachableTarget {
    /// MortCast: return the schedule at the bound of k, silently.
    #[default]
    Ceiling,
    /// The same schedules, with the shortfall of every such year and sex in
    /// [`Mortcast::shortfall`].
    Report,
    /// Refuse ([`MortcastError::Unreachable`]).
    Error,
}

/// `mortcast()`'s settings: its defaults, and lifex's options.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MortcastOptions {
    /// Rotate b_x (`rotate`; MortCast's default `TRUE`).
    pub rotate: bool,
    /// `a0rule` (default Andreev-Kingkade).
    pub a0rule: A0Rule,
    /// `constrain.all.ages`: male rates at least the female ones at every age (default: at the
    /// oldest ages only, from age 100 for single years and the 23rd group for abridged ones)
    /// whenever the female target e0 exceeds the male one.
    pub constrain_all_ages: bool,
    /// The rotation's e0l, e0u and p (MortCast's `mortcast()` always uses the defaults).
    pub rotation: Rotation,
    pub unreachable: UnreachableTarget,
}

impl MortcastOptions {
    /// MortCast's defaults (`rotate = TRUE`).
    pub fn mortcast_defaults() -> Self {
        MortcastOptions {
            rotate: true,
            ..Default::default()
        }
    }
}

/// Whether a year's target was met.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TargetStatus {
    /// Within 0.01 years, in MortCast's life table.
    Met,
    /// Above the e0 of the schedule at the bound of k (`LCEoKtC`'s code 1 after the retry).
    AboveCeiling,
    /// Below the e0 of the schedule at the other bound (code -1 after the retry).
    BelowFloor,
}

/// One sex's projection.  `mx` has one row per age group; `lx`, `nlx` and `sr` (returned by R
/// with `keep.lt = TRUE`) have one fewer for abridged groups (0-4 collapsed).  `k`, `e0` and
/// `status` are not in R's value: the k of each year's schedule, its e0 in MortCast's life
/// table, and whether the target was met.
#[derive(Clone, Debug, PartialEq)]
pub struct SexForecast {
    pub mx: Vec<f64>,
    pub lx: Vec<f64>,
    pub nlx: Vec<f64>,
    pub sr: Vec<f64>,
    pub k: Vec<f64>,
    pub e0: Vec<f64>,
    pub status: Vec<TargetStatus>,
}

/// A target that could not be reached ([`UnreachableTarget::Report`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Shortfall {
    pub sex: Sex,
    pub period: usize,
    pub target: f64,
    /// The e0 of the schedule returned, in MortCast's life table.
    pub reached: f64,
}

/// `mortcast()`'s value.
#[derive(Clone, Debug, PartialEq)]
pub struct Mortcast {
    pub ages: Vec<i32>,
    pub nx: i32,
    pub female: SexForecast,
    pub male: SexForecast,
    /// With [`UnreachableTarget::Report`], every year and sex whose target was not met.
    pub shortfall: Option<Vec<Shortfall>>,
}

/// The result of `LCEoKtC`: its code (-1, 0, 1), the k of the schedule left in the buffers, and
/// that schedule's e0.
struct Search {
    code: i32,
    k: f64,
    e0: f64,
}

/// Buffers for the search.
struct Work {
    lt: Columns,
    mxm: Vec<f64>,
    lt_l: Vec<f64>,
    lt_u: Vec<f64>,
    llm: Vec<f64>,
    lm: Vec<f64>,
}

/// `get_constrained_mortality`: exp(a + b k), at least the constraint when it is positive.
#[inline]
fn constrained_mx(a: f64, b: f64, k: f64, c: f64) -> f64 {
    let mx = (a + b * k).exp();
    if c > 0.0 && mx < c { c } else { mx }
}

/// `LCEoKtC`: the schedule whose e0 is `eop`, by bisection on k in [kl, ku].  On return
/// `w.mxm` holds the rates and `w.llm`, `w.lm` the life table's person-years and survivors.
#[allow(clippy::too_many_arguments)]
fn lc_eo_kt(
    sex: Sex,
    nx: i32,
    ax: &[f64],
    bx: &[f64],
    eop: f64,
    mut kl: f64,
    mut ku: f64,
    constraints: &[f64],
    rule: A0Rule,
    w: &mut Work,
    period: usize,
) -> Result<Search, MortcastError> {
    let nage = ax.len();
    let nxu = if nx == 1 { 1 } else { 5 };
    let fill = |w: &mut Work, k: f64| {
        for i in 0..nage {
            w.mxm[i] = constrained_mx(ax[i], bx[i], k, constraints[i]);
        }
    };
    fill(w, kl);
    life_table_for_lc(sex, nxu, &w.mxm, rule, &mut w.lt, &mut w.lt_l, &mut w.lm);
    let e_l = sum_c(&w.lt_l);
    if eop < e_l {
        w.llm.copy_from_slice(&w.lt_l);
        return Ok(Search {
            code: -1,
            k: kl,
            e0: e_l,
        });
    }
    fill(w, ku);
    life_table_for_lc(sex, nxu, &w.mxm, rule, &mut w.lt, &mut w.lt_u, &mut w.lm);
    let e_u = sum_c(&w.lt_u);
    if eop > e_u {
        w.llm.copy_from_slice(&w.lt_u);
        return Ok(Search {
            code: 1,
            k: ku,
            e0: e_u,
        });
    }
    let mut k2 = 0.5 * (kl + ku);
    fill(w, k2);
    life_table_for_lc(sex, nxu, &w.mxm, rule, &mut w.lt, &mut w.llm, &mut w.lm);
    let mut lteo = sum_c(&w.llm);
    while (lteo - eop).abs() > 0.01 {
        if lteo < eop {
            kl = k2;
        } else {
            ku = k2;
        }
        let next = 0.5 * (kl + ku);
        if next == kl || next == ku {
            // The interval cannot be split further: R's loop would run for ever.
            return Err(MortcastError::BisectionStalled {
                sex: sex.name(),
                period,
                target: eop,
                kl,
                ku,
            });
        }
        k2 = next;
        fill(w, k2);
        life_table_for_lc(sex, nxu, &w.mxm, rule, &mut w.lt, &mut w.llm, &mut w.lm);
        lteo = sum_c(&w.llm);
    }
    Ok(Search {
        code: 0,
        k: k2,
        e0: lteo,
    })
}

/// `get_sx`: survival ratios from the person-years (`n` of them), radix 1.
fn get_sx(llm: &[f64], sx: &mut [f64], nx: i32) {
    let n = llm.len();
    let oei = n - 1;
    let nxf = nx as f64;
    sx[0] = llm[0] / nxf;
    for i in 1..oei {
        sx[i] = if llm[i - 1] == 0.0 {
            (-nxf).exp()
        } else {
            llm[i] / llm[i - 1]
        };
    }
    let mut sum_ll = 0.0;
    for &v in &llm[oei..n] {
        sum_ll += v;
    }
    sx[oei] = if (sum_ll + llm[oei - 1]) == 0.0 || sum_ll == 0.0 {
        (-nxf).exp()
    } else {
        sum_ll / (sum_ll + llm[oei - 1])
    };
    if sx[oei] > sx[oei - 1] {
        sx[oei] = sx[oei - 1];
    }
}

/// The C function `LC` for one sex.
#[allow(clippy::too_many_arguments)]
fn lc(
    sex: Sex,
    nx: i32,
    ax: &[f64],
    bxt: &[f64],
    eop: &[f64],
    kl: &[f64],
    ku: &[f64],
    constrain: i32,
    female_mx: &[f64],
    female_e0: &[f64],
    rule: A0Rule,
) -> Result<SexForecast, MortcastError> {
    let nage = ax.len();
    let npred = eop.len();
    let nagem1 = if nx == 1 { nage } else { nage - 1 };
    let cage: i64 = match constrain {
        1 => {
            if nx == 1 {
                100
            } else {
                22
            }
        }
        2 => 0,
        _ => -1,
    };
    let mut w = Work {
        lt: Columns::default(),
        mxm: vec![0.0; nage],
        lt_l: vec![0.0; nagem1],
        lt_u: vec![0.0; nagem1],
        llm: vec![0.0; nagem1],
        lm: vec![0.0; nagem1],
    };
    let mut fmx = vec![-1.0; nage];
    let mut sx = vec![0.0; nagem1];
    let mut out = SexForecast {
        mx: vec![0.0; nage * npred],
        lx: vec![0.0; nagem1 * npred],
        nlx: vec![0.0; nagem1 * npred],
        sr: vec![0.0; nagem1 * npred],
        k: vec![0.0; npred],
        e0: vec![0.0; npred],
        status: vec![TargetStatus::Met; npred],
    };
    for pred in 0..npred {
        let e = eop[pred];
        if constrain > 0 && (nage as i64) > cage {
            let c = cage as usize;
            if female_e0[pred] > e {
                fmx[c..nage].copy_from_slice(&female_mx[c + pred * nage..(pred + 1) * nage]);
            } else {
                fmx[c..nage].fill(-1.0);
            }
        }
        let bx = &bxt[pred * nage..(pred + 1) * nage];
        let mut s = lc_eo_kt(
            sex, nx, ax, bx, e, kl[pred], ku[pred], &fmx, rule, &mut w, pred,
        )?;
        if s.code == -1 {
            // move kl if not sufficient
            s = lc_eo_kt(
                sex,
                nx,
                ax,
                bx,
                e,
                (kl[pred] + kl[pred] - ku[pred]).min(f64::MAX.ln()),
                kl[pred],
                &fmx,
                rule,
                &mut w,
                pred,
            )?;
        } else if s.code == 1 {
            // move ku if not sufficient
            s = lc_eo_kt(
                sex,
                nx,
                ax,
                bx,
                e,
                ku[pred],
                (ku[pred] - (kl[pred] - ku[pred])).max(f64::MIN_POSITIVE.ln()),
                &fmx,
                rule,
                &mut w,
                pred,
            )?;
        }
        get_sx(&w.llm, &mut sx, nx);
        out.sr[pred * nagem1..(pred + 1) * nagem1].copy_from_slice(&sx);
        out.mx[pred * nage..pred * nage + nagem1].copy_from_slice(&w.mxm[..nagem1]);
        out.lx[pred * nagem1..(pred + 1) * nagem1].copy_from_slice(&w.lm);
        out.nlx[pred * nagem1..(pred + 1) * nagem1].copy_from_slice(&w.llm);
        if nx > 1 {
            out.mx[nagem1 + pred * nage] = w.mxm[nagem1];
        }
        out.k[pred] = s.k;
        out.e0[pred] = s.e0;
        out.status[pred] = match s.code {
            0 => TargetStatus::Met,
            1 => TargetStatus::AboveCeiling,
            _ => TargetStatus::BelowFloor,
        };
    }
    Ok(out)
}

/// `mortcast(e0m, e0f, lc.pars, rotate, keep.lt = TRUE, constrain.all.ages, a0rule)`: the rates
/// of each sex and year whose e0, in MortCast's life table, is the target to within 0.01 years.
///
/// B_x(t) is [`rotate_leecarter`] at the mean of the female and male targets (or b_x without
/// rotation); the female rates are found first, then the male ones, constrained to be at least
/// the female rates at the oldest ages (from age 100 for single years) in the years whose female
/// target exceeds the male one.  A target outside the e0 range of k's bounds is retried once with
/// the range moved outward; if it is still outside, the schedule at the bound is returned
/// (MortCast issue #7: see [`UnreachableTarget`]).
pub fn mortcast(
    e0m: &[f64],
    e0f: &[f64],
    lc_pars: &CoherentLeeCarter,
    opts: &MortcastOptions,
) -> Result<Mortcast, MortcastError> {
    let npred = e0f.len();
    if e0m.len() != npred {
        return Err(MortcastError::Shape(format!(
            "{} male and {} female e0 values",
            e0m.len(),
            npred
        )));
    }
    let nage = lc_pars.ages.len();
    if lc_pars.nx > 1 && nage < 7 {
        return Err(MortcastError::Shape(
            "MortCast's abridged life table needs at least seven age groups".into(),
        ));
    }
    let bxt = if opts.rotate {
        let mean: Vec<f64> = e0f.iter().zip(e0m).map(|(f, m)| (f + m) / 2.0).collect();
        rotate_leecarter(&lc_pars.bx, &lc_pars.ultimate_bx, &mean, &opts.rotation)?
    } else {
        let mut b = Vec::with_capacity(nage * npred);
        for _ in 0..npred {
            b.extend_from_slice(&lc_pars.bx);
        }
        b
    };
    let (kl_m, ku_m) = kranges(&bxt, &lc_pars.male.ax);
    let (kl_f, ku_f) = kranges(&bxt, &lc_pars.female.ax);
    let empty = vec![0.0; nage * npred];
    let female = lc(
        Sex::Female,
        lc_pars.nx,
        &lc_pars.female.ax,
        &bxt,
        e0f,
        &kl_f,
        &ku_f,
        0,
        &empty,
        e0f,
        opts.a0rule,
    )?;
    let male = lc(
        Sex::Male,
        lc_pars.nx,
        &lc_pars.male.ax,
        &bxt,
        e0m,
        &kl_m,
        &ku_m,
        if opts.constrain_all_ages { 2 } else { 1 },
        &female.mx,
        e0f,
        opts.a0rule,
    )?;
    let mut missed = Vec::new();
    for (sex, f, target) in [(Sex::Female, &female, e0f), (Sex::Male, &male, e0m)] {
        for t in 0..npred {
            if f.status[t] != TargetStatus::Met {
                missed.push(Shortfall {
                    sex,
                    period: t,
                    target: target[t],
                    reached: f.e0[t],
                });
            }
        }
    }
    let shortfall = match opts.unreachable {
        UnreachableTarget::Ceiling => None,
        UnreachableTarget::Report => Some(missed),
        UnreachableTarget::Error => {
            if let Some(s) = missed.first() {
                return Err(MortcastError::Unreachable {
                    sex: s.sex.name(),
                    period: s.period,
                    target: s.target,
                    reached: s.reached,
                });
            }
            None
        }
    };
    Ok(Mortcast {
        ages: lc_pars.ages.clone(),
        nx: lc_pars.nx,
        female,
        male,
        shortfall,
    })
}
