//! A forecast as MDMx's `R/bayeslife_forecast.R` makes it from bayesLife's chains: every chain
//! predicts female e0 from all its stored draws after the burn-in, with its own seed, and male
//! e0 through the gap model in the same random stream; the chains' trajectories are pooled and
//! summarised by year.

use crate::data::Prepared;
use crate::gap::{GapError, GapEstimates, GapOptions, MaleInputs, predict_male};
use crate::projection::{
    BoundCounts, ChainDraws, CountryTrajectories, LowerBound, ProjectionError, project_female,
    quantile7, reconstructed_matrix, select_draws, stored_after_burnin,
};
use crate::samplers::RandomSource;
use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum ForecastError {
    #[error(transparent)]
    Projection(#[from] ProjectionError),
    #[error(transparent)]
    Gap(#[from] GapError),
}

/// One chain's female and male trajectories, and how often the lower bound acted.
pub struct ChainForecast {
    pub female: Vec<CountryTrajectories>,
    pub male: Vec<CountryTrajectories>,
    pub counts: BoundCounts,
}

/// One chain's forecast (`e0.predict(nr.traj = all stored draws after burn-in)` and then
/// `e0.jmale.predict` in the same random stream).
#[allow(clippy::too_many_arguments)]
pub fn forecast_chain<S: RandomSource + ?Sized>(
    prepared: &Prepared,
    male: &[Vec<f64>],
    chain: &ChainDraws,
    burnin: u64,
    end_year: i32,
    bound: Option<LowerBound>,
    est: &GapEstimates,
    gap: &GapOptions,
    p1: f64,
    p2: f64,
    rng: &mut S,
) -> Result<ChainForecast, ForecastError> {
    let chains = std::slice::from_ref(chain);
    // MDMx asks for every stored draw after burn-in (nr.traj = get.stored.mcmc.length)
    let all = stored_after_burnin(chains, burnin);
    let draws = select_draws(chains, burnin, Some(all))?;
    let mut counts = BoundCounts::default();
    let female = project_female(
        prepared,
        chains,
        &draws,
        end_year,
        p1,
        p2,
        bound,
        rng,
        &mut counts,
    )?;
    let frec = reconstructed_matrix(prepared, &female);
    let inputs: Vec<MaleInputs> = (0..prepared.n_countries())
        .map(|k| MaleInputs {
            code: prepared.codes[k],
            female: &frec[k],
            male: &male[k],
        })
        .collect();
    let (male_traj, _) = predict_male(
        &prepared.years,
        prepared.years.len() - 1,
        &inputs,
        &female,
        est,
        gap,
        rng,
    )?;
    Ok(ChainForecast {
        female,
        male: male_traj,
        counts,
    })
}

/// The quantiles MDMx keeps: median, 10 %, 90 %, 2.5 % and 97.5 %.
pub const PROBS: [f64; 5] = [0.5, 0.1, 0.9, 0.025, 0.975];

/// One row of MDMx's `forecasts.csv`.
#[derive(Clone, Debug, PartialEq)]
pub struct ForecastRow {
    pub code: i64,
    pub sex: &'static str,
    pub year: i32,
    /// median, q10, q90, q025, q975
    pub q: [f64; 5],
}

/// One row of MDMx's `lowtail.csv`.
#[derive(Clone, Debug, PartialEq)]
pub struct LowTail {
    pub code: i64,
    pub n_traj: usize,
    pub below20_any: f64,
    pub below20_end: f64,
}

/// Pools the chains' trajectories (chain 1's first, as R's `cbind`) and summarises each year
/// after the origin: female, male and both sexes (their mean), and the low tail of the female
/// trajectories.
pub fn summarise(
    chains: &[ChainForecast],
    origin: i32,
    end_year: i32,
) -> (Vec<ForecastRow>, Vec<LowTail>) {
    let mut rows = Vec::new();
    let mut low = Vec::new();
    let nc = chains[0].female.len();
    for k in 0..nc {
        let code = chains[0].female[k].code;
        let years = &chains[0].female[k].years;
        let pooled = |which: &dyn Fn(&ChainForecast) -> &CountryTrajectories| -> Vec<Vec<f64>> {
            (0..years.len())
                .map(|t| {
                    chains
                        .iter()
                        .flat_map(|c| which(c).traj[t].iter().copied())
                        .collect()
                })
                .collect()
        };
        let f = pooled(&|c| &c.female[k]);
        let m = pooled(&|c| &c.male[k]);
        let keep: Vec<usize> = (0..years.len())
            .filter(|&t| years[t] > origin && years[t] <= end_year)
            .collect();
        let n = f[0].len();
        let below_any = (0..n)
            .filter(|&j| keep.iter().map(|&t| f[t][j]).fold(f64::INFINITY, f64::min) < 20.0)
            .count();
        let last = *keep.last().expect("years after the origin");
        let below_end = (0..n).filter(|&j| f[last][j] < 20.0).count();
        low.push(LowTail {
            code,
            n_traj: n,
            below20_any: below_any as f64 / n as f64,
            below20_end: below_end as f64 / n as f64,
        });
        for sex in ["female", "male", "both"] {
            for &t in &keep {
                let x: Vec<f64> = match sex {
                    "female" => f[t].clone(),
                    "male" => m[t].clone(),
                    _ => f[t].iter().zip(&m[t]).map(|(a, b)| (a + b) / 2.0).collect(),
                };
                let q = PROBS.map(|p| quantile7(&x, p));
                rows.push(ForecastRow {
                    code,
                    sex,
                    year: years[t],
                    q,
                });
            }
        }
    }
    (rows, low)
}
