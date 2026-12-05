//! Projection of female e0: bayesLife 5.3-1's `generate.e0.trajectory` and
//! `run.e0.projection.for.all.countries` (annual model), with the draws chosen as
//! `e0.prediction.setup` and `create.thinned.e0.mcmc` choose them.
//!
//! By default lifex reproduces bayesLife: a trajectory's error has no lower bound (bayesLife
//! issue #9, <https://github.com/PPgp/bayesLife/issues/9>), and a trajectory that leaves the
//! spread table (e0 below 0) stops the prediction, as in R, unless it leaves the table in the
//! year before its last.  There R's spread look-up gives NA, `rnorm` returns NaN without drawing
//! a number and warns "NAs produced", and no later year calls the compiled `g.dl6` that stops R
//! otherwise, so the last year is NaN and the prediction goes on ([`BoundCounts::nan`] counts
//! these years).  Two fixes: [`LowerBound`], MDMx's (its BL-16), redraws an error that would take
//! e0 below the bound, up to `max_tries` draws in all, and sets e0 to the bound if every draw
//! fails; [`TrajectorySettings::stop_negative_e0`] stops the prediction in that last year too.
//!
//! With bayesLife's `constant.variance` the error's sd is omega at every level, so the spread
//! table is not read and a trajectory never stops ([`TrajectorySettings::constant_variance`]).

use crate::dl::{DlPars, g_dl};
use crate::samplers::{RandomSource, rnorm};
use crate::spread;
use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum ProjectionError {
    /// The spread look-up has no value at this level, so the next year cannot be projected
    /// (bayesLife issue #9): before the last projected year bayesLife stops too; in the year
    /// before the last only with the fix `stop_negative_e0`.
    #[error(
        "country {code}: a trajectory reached e0 {value}, outside the spread table, so its next \
         year cannot be projected (bayesLife issue #9; the fix lower_bound bounds the trajectories)"
    )]
    OutsideSpreadTable { code: i64, value: f64 },
    #[error("no posterior draws left after burn-in")]
    NoDraws,
    #[error("present year {0} is not a year of the data")]
    PresentYear(i32),
    #[error("{pars} draws of the country parameters but {omega} of omega")]
    DrawLengths { pars: usize, omega: usize },
}

/// MDMx's lower bound on female e0 trajectories (its patch BL-16, a fix of bayesLife issue #9).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LowerBound {
    pub lower: f64,
    pub max_tries: usize,
}

/// How often the lower bound acted, and how many trajectory-years are NaN.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BoundCounts {
    /// trajectory-years whose error was redrawn
    pub redraws: u64,
    /// trajectory-years set to the bound
    pub clamped: u64,
    /// trajectory-years that are NaN: the last projected year of a trajectory that left the
    /// spread table the year before, each one of R's "NAs produced" warnings
    pub nan: u64,
}

/// What a trajectory needs besides its draw: the double-logistic's `dl.p1` and `dl.p2`,
/// bayesLife's `constant.variance`, MDMx's lower bound if any, and whether a trajectory that
/// leaves the spread table in the year before its last stops the prediction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrajectorySettings {
    pub p1: f64,
    pub p2: f64,
    /// bayesLife's `constant.variance` (`meta$constant.variance`): the error's sd is omega, not
    /// omega s(e0).
    pub constant_variance: bool,
    /// MDMx's fix of bayesLife issue #9; `None` is bayesLife's behaviour.
    pub lower_bound: Option<LowerBound>,
    /// The fix `stop_negative_e0`: a trajectory that leaves the spread table in the year before
    /// its last stops the prediction, as it does in any earlier year.  `false` is bayesLife's
    /// behaviour: the last year is NaN and the prediction goes on.
    pub stop_negative_e0: bool,
}

impl TrajectorySettings {
    /// bayesLife's trajectories with these `dl.p1` and `dl.p2`.
    pub fn new(p1: f64, p2: f64) -> Self {
        TrajectorySettings {
            p1,
            p2,
            constant_variance: false,
            lower_bound: None,
            stop_negative_e0: false,
        }
    }
}

/// `generate.e0.trajectory(x, l.start, kap, n.proj, p1, p2)`: `n_proj` annual steps from
/// `l_start`, each the previous level plus its expected gain plus a normal error with sd
/// `kap * s(level)`, evaluated in bayesLife's order, `(previous + gain) + error`.
#[allow(clippy::too_many_arguments)]
pub fn generate_e0_trajectory<S: RandomSource + ?Sized>(
    x: &DlPars,
    l_start: f64,
    kap: f64,
    n_proj: usize,
    p1: f64,
    p2: f64,
    bound: Option<LowerBound>,
    rng: &mut S,
    counts: &mut BoundCounts,
) -> Result<Vec<f64>, f64> {
    let settings = TrajectorySettings {
        lower_bound: bound,
        ..TrajectorySettings::new(p1, p2)
    };
    generate_trajectory(x, l_start, kap, n_proj, &settings, rng, counts)
}

/// `generate.e0.trajectory(x, l.start, kap, n.proj, p1, p2, const.var)` with the settings of
/// [`TrajectorySettings`]: with constant variance the error's sd is `kap`.  Fails with the level
/// at which the spread table has no value (without constant variance), unless that level is the
/// year before the last: then, as in R, the last year is NaN, no random number is drawn for it
/// (R's `rnorm` returns NaN for a missing sd before drawing) and `counts.nan` counts it.
pub fn generate_trajectory<S: RandomSource + ?Sized>(
    x: &DlPars,
    l_start: f64,
    kap: f64,
    n_proj: usize,
    settings: &TrajectorySettings,
    rng: &mut S,
    counts: &mut BoundCounts,
) -> Result<Vec<f64>, f64> {
    let (p1, p2) = (settings.p1, settings.p2);
    let mut proj = Vec::with_capacity(n_proj);
    let mut prev = l_start;
    for t in 0..n_proj {
        let s = if settings.constant_variance {
            1.0
        } else {
            match spread::lookup(prev) {
                Some(s) => s,
                // R's next year would call g.dl6 on NaN and stop; in the last year nothing
                // follows (and a NaN level stops R in g.dl6 at once)
                None if t + 1 == n_proj && !settings.stop_negative_e0 && !prev.is_nan() => {
                    proj.push(prev + g_dl(x, prev, p1, p2) + f64::NAN);
                    counts.nan += 1;
                    break;
                }
                None => return Err(prev),
            }
        };
        let step = prev + g_dl(x, prev, p1, p2);
        let sd = kap * s;
        let mut v = step + rnorm(rng, 0.0, sd);
        if let Some(b) = settings.lower_bound {
            let mut tries = 1;
            while v < b.lower && tries < b.max_tries {
                v = step + rnorm(rng, 0.0, sd);
                tries += 1;
            }
            if tries > 1 {
                counts.redraws += 1;
            }
            if v < b.lower {
                v = b.lower;
                counts.clamped += 1;
            }
        }
        proj.push(v);
        prev = v;
    }
    Ok(proj)
}

/// Country `code`'s trajectories, as the loop over draws of `run.e0.projection.for.all.countries`
/// makes them: for each draw `j`, `n_proj` steps from `l_start` with that draw's parameters
/// `pars[j]` and omega `omega[j]`, the draws in order from one random stream.  Returns
/// `traj[t][j]`, year `t` (the first projected year is 0) of draw `j`; bayesLife puts `l_start`
/// in the row before.
#[allow(clippy::too_many_arguments)]
pub fn country_trajectories<S: RandomSource + ?Sized>(
    code: i64,
    pars: &[DlPars],
    omega: &[f64],
    l_start: f64,
    n_proj: usize,
    settings: &TrajectorySettings,
    rng: &mut S,
    counts: &mut BoundCounts,
) -> Result<Vec<Vec<f64>>, ProjectionError> {
    if pars.len() != omega.len() {
        return Err(ProjectionError::DrawLengths {
            pars: pars.len(),
            omega: omega.len(),
        });
    }
    let mut traj: Vec<Vec<f64>> = vec![Vec::with_capacity(pars.len()); n_proj];
    for (x, &kap) in pars.iter().zip(omega) {
        let path = generate_trajectory(x, l_start, kap, n_proj, settings, rng, counts)
            .map_err(|value| ProjectionError::OutsideSpreadTable { code, value })?;
        for (t, v) in path.into_iter().enumerate() {
            traj[t].push(v);
        }
    }
    Ok(traj)
}

/// One chain's stored draws, in storage order, as bayesLife keeps them: the starting state is
/// draw 1, then every `thin`-th iteration.
pub struct ChainDraws<'a> {
    pub thin: u64,
    /// omega of each stored draw
    pub omega: &'a [f64],
    /// `countries[c][d]`: country c's parameters in stored draw d
    pub countries: Vec<&'a [DlPars]>,
}

/// bayesTFR's `get.thinned.burnin`: the number of stored draws that a burn-in of `burnin`
/// iterations removes.
pub fn thinned_burnin(thin: u64, burnin: u64) -> usize {
    if burnin == 0 {
        return 0;
    }
    if thin == 1 {
        return burnin as usize;
    }
    1 + if burnin >= thin {
        r_seq_by(thin as f64, burnin as f64, thin as f64).len()
    } else {
        0
    }
}

/// R's `seq(from, to, by = by)` for `by > 0`.
pub fn r_seq_by(from: f64, to: f64, by: f64) -> Vec<f64> {
    let del = to - from;
    if del == 0.0 && to == 0.0 {
        return vec![to];
    }
    let dd = del.abs() / to.abs().max(from.abs());
    if dd < 100.0 * f64::EPSILON {
        return vec![from];
    }
    let n = (del / by + 1e-10) as i64;
    (0..=n).map(|i| (from + i as f64 * by).min(to)).collect()
}

/// bayesTFR's `get.stored.mcmc.length`: the stored draws left in all chains after a burn-in of
/// `burnin` iterations.
pub fn stored_after_burnin(chains: &[ChainDraws], burnin: u64) -> usize {
    chains
        .iter()
        .map(|c| c.omega.len().saturating_sub(thinned_burnin(c.thin, burnin)))
        .sum()
}

/// The draws a prediction uses (`e0.prediction.setup` and `create.thinned.e0.mcmc`): after a
/// burn-in of `burnin` iterations in each chain, the chains' stored draws are put end to end;
/// `nr_traj` (default the smaller of 2,000 and their number) sets a thinning
/// `thin = floor(stored / nr_traj * mcthin)`, and when that is coarser than the chains' own the
/// draws at `unique(round(seq(1, stored, by = thin / mcthin)))` are kept.  Returns, for each kept
/// draw, (chain, stored draw index).
pub fn select_draws(
    chains: &[ChainDraws],
    burnin: u64,
    nr_traj: Option<usize>,
) -> Result<Vec<(usize, usize)>, ProjectionError> {
    let mut all = Vec::new();
    for (c, ch) in chains.iter().enumerate() {
        let tb = thinned_burnin(ch.thin, burnin);
        for d in tb..ch.omega.len() {
            all.push((c, d));
        }
    }
    let stored = all.len();
    if stored == 0 {
        return Err(ProjectionError::NoDraws);
    }
    let mcthin = chains.iter().map(|c| c.thin).max().unwrap_or(1) as f64;
    let nr_traj = nr_traj.map_or(stored.min(2000), |n| n.min(stored));
    let thin = ((stored as f64) / (nr_traj as f64) * mcthin).floor();
    if thin == 0.0 {
        return Err(ProjectionError::NoDraws);
    }
    if thin > mcthin {
        let mut idx: Vec<usize> = r_seq_by(1.0, stored as f64, thin / mcthin)
            .into_iter()
            .map(|v| v.round_ties_even() as usize)
            .collect();
        idx.dedup();
        Ok(idx.into_iter().map(|i| all[i - 1]).collect())
    } else {
        Ok(all)
    }
}

/// R's `quantile(x, p)` (type 7) of values without NaN.
pub fn quantile7(x: &[f64], p: f64) -> f64 {
    let mut v: Vec<f64> = x.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).expect("no NaN"));
    let n = v.len();
    let index = 1.0 + ((n as f64) - 1.0).max(0.0) * p;
    let lo = index.floor() as usize;
    let hi = index.ceil() as usize;
    let mut q = v[lo - 1];
    if index > lo as f64 && v[hi - 1] != q {
        let h = index - lo as f64;
        q = (1.0 - h) * q + h * v[hi - 1];
    }
    q
}

/// R's `quantile(x, p, na.rm = TRUE)` (type 7): NaN values are dropped, and with none left the
/// result is NaN (R's NA).
pub fn quantile7_na_rm(x: &[f64], p: f64) -> f64 {
    let v: Vec<f64> = x.iter().copied().filter(|v| !v.is_nan()).collect();
    if v.is_empty() {
        f64::NAN
    } else {
        quantile7(&v, p)
    }
}

/// One country's female e0 trajectories: `years` (the present year, then each projected year)
/// by trajectory, as bayesLife saves them (`traj_country<code>.rda`).
#[derive(Clone, Debug)]
pub struct CountryTrajectories {
    pub code: i64,
    pub years: Vec<i32>,
    /// `traj[t][j]`: year t, trajectory j
    pub traj: Vec<Vec<f64>>,
    /// The medians that fill the years between the last observation and the present year
    /// (`e0.matrix.reconstructed`), with their years.
    pub reconstructed: Vec<(i32, f64)>,
}

/// `run.e0.projection.for.all.countries` for the annual model (`ignore.last.observed = FALSE`):
/// each country's trajectories from its last observed e0 to `end_year`, one per selected draw,
/// with the years between its last observation and the present year projected too and then
/// summarised by their medians.  The countries, the draws and the years are visited in
/// bayesLife's order, so that with R's generators the trajectories are R's.  The run's
/// `constant.variance` is read from `prepared`.  bayesLife's behaviour in the year before the last
/// ([`project_female_with`] takes the fix `stop_negative_e0`).
#[allow(clippy::too_many_arguments)]
pub fn project_female<S: RandomSource + ?Sized>(
    prepared: &crate::data::Prepared,
    chains: &[ChainDraws],
    draws: &[(usize, usize)],
    end_year: i32,
    p1: f64,
    p2: f64,
    bound: Option<LowerBound>,
    rng: &mut S,
    counts: &mut BoundCounts,
) -> Result<Vec<CountryTrajectories>, ProjectionError> {
    let settings = TrajectorySettings {
        lower_bound: bound,
        ..TrajectorySettings::new(p1, p2)
    };
    project_female_with(prepared, chains, draws, end_year, &settings, rng, counts)
}

/// [`project_female`] with the trajectories' settings given whole; their `constant_variance` is
/// the run's, read from `prepared`.
pub fn project_female_with<S: RandomSource + ?Sized>(
    prepared: &crate::data::Prepared,
    chains: &[ChainDraws],
    draws: &[(usize, usize)],
    end_year: i32,
    settings: &TrajectorySettings,
    rng: &mut S,
    counts: &mut BoundCounts,
) -> Result<Vec<CountryTrajectories>, ProjectionError> {
    let present_year = *prepared.years.last().expect("years");
    let le0 = prepared.years.len() - 1; // 0-based index of the present year
    let nr_project = (end_year - present_year).max(0) as usize;
    let settings = TrajectorySettings {
        constant_variance: prepared.constant_variance,
        ..*settings
    };
    let omega: Vec<f64> = draws.iter().map(|&(ch, d)| chains[ch].omega[d]).collect();
    let mut out = Vec::with_capacity(prepared.n_countries());
    for (c, &code) in prepared.codes.iter().enumerate() {
        let all_e0 = &prepared.e0[c];
        let tc_end = *prepared.observed[c].last().expect("observed years");
        let t_end = tc_end.min(le0);
        let nmissing = le0 - t_end;
        let this_nr = nr_project + nmissing;
        let start = all_e0[t_end];
        let pars: Vec<DlPars> = draws
            .iter()
            .map(|&(ch, d)| chains[ch].countries[c][d])
            .collect();
        let projected =
            country_trajectories(code, &pars, &omega, start, this_nr, &settings, rng, counts)?;
        let mut traj = Vec::with_capacity(this_nr + 1);
        traj.push(vec![start; draws.len()]);
        traj.extend(projected);
        let mut reconstructed = Vec::new();
        if nmissing > 0 {
            // bayesLife's medians take na.rm = TRUE
            for k in 1..=nmissing {
                reconstructed.push((prepared.years[t_end + k], quantile7_na_rm(&traj[k], 0.5)));
            }
            traj.drain(0..nmissing);
            let med = quantile7_na_rm(&traj[0], 0.5);
            traj[0].iter_mut().for_each(|v| *v = med);
        }
        out.push(CountryTrajectories {
            code,
            years: (present_year..=present_year + nr_project as i32).collect(),
            traj,
            reconstructed,
        });
    }
    Ok(out)
}

/// bayesLife's `e0.matrix.reconstructed`: each country's e0 by year, with the projected medians
/// in the years between its last observation and the present year.
pub fn reconstructed_matrix(
    prepared: &crate::data::Prepared,
    trajectories: &[CountryTrajectories],
) -> Vec<Vec<f64>> {
    prepared
        .e0
        .iter()
        .zip(trajectories)
        .map(|(row, t)| {
            let mut r = row.clone();
            for &(year, v) in &t.reconstructed {
                if let Some(i) = prepared.years.iter().position(|&y| y == year) {
                    r[i] = v;
                }
            }
            r
        })
        .collect()
}
