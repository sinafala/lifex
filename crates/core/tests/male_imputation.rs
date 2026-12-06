//! A male projection in which a population's male e0 ends more years before the present year than
//! the prediction projects, against bayesLife (`fixtures/make_fixtures_male_imputation.R`, case M:
//! the synthetic file, two projected years, 1959 and 1960, male e0 observed to 1957 for 90001 and
//! to 1955 for 90002).  bayesLife's `.do.jmale.predict` fills the male years before the present
//! year with weights `W`, one per projected year, so 90002's third year to fill is NA and the
//! projection stops at 90002 ("missing value where TRUE/FALSE needed"), after writing 90001's
//! trajectories.  lifex stops at the same population by default.  With the fix
//! `impute_male_beyond_projection` it fills every year, and its trajectories are those bayesLife
//! computes with its weights extended to every year it fills, from R's female prediction and R's
//! generator.

mod common;

use common::{MaxDiff, load};
use lifex_core::gap::{GapError, GapEstimates, GapOptions, MaleInputs, predict_male};
use lifex_core::projection::CountryTrajectories;
use lifex_core::rrng::RRng;
use std::collections::HashMap;

const APPLE: bool = cfg!(all(target_os = "macos", target_arch = "aarch64"));

/// R's seed before `e0.jmale.predict`.
const SEED: i32 = 21;

/// A matrix R wrote by population and year (column-major): the populations in R's order, the
/// years, and each population's values.
fn matrix(name: &str) -> (Vec<i64>, Vec<i32>, Vec<Vec<f64>>) {
    let t = load(name);
    let (mut codes, mut years, mut values) = (Vec::new(), Vec::new(), Vec::<Vec<f64>>::new());
    for i in 0..t.len() {
        let code = t.f(i, "country_code") as i64;
        if codes.last() != Some(&code) {
            codes.push(code);
            values.push(Vec::new());
        }
        if codes.len() == 1 {
            years.push(t.f(i, "year") as i32);
        }
        values.last_mut().unwrap().push(t.f(i, "value"));
    }
    assert!(values.iter().all(|v| v.len() == years.len()), "{name}");
    (codes, years, values)
}

/// Trajectories R wrote as (country_code, year, traj, value), in the populations' order.
fn trajectories(name: &str, codes: &[i64]) -> Vec<CountryTrajectories> {
    let t = load(name);
    let mut by: HashMap<(i64, i32, usize), f64> = HashMap::new();
    let mut years: Vec<i32> = Vec::new();
    let mut ntraj = 0;
    for i in 0..t.len() {
        let (code, year, j) = (
            t.f(i, "country_code") as i64,
            t.f(i, "year") as i32,
            t.f(i, "traj") as usize,
        );
        if !years.contains(&year) {
            years.push(year);
        }
        ntraj = ntraj.max(j);
        by.insert((code, year, j), t.f(i, "value"));
    }
    years.sort_unstable();
    codes
        .iter()
        .map(|&code| CountryTrajectories {
            code,
            years: years.clone(),
            traj: years
                .iter()
                .map(|&y| (1..=ntraj).map(|j| by[&(code, y, j)]).collect())
                .collect(),
            reconstructed: Vec::new(),
        })
        .collect()
}

fn estimates() -> GapEstimates {
    let t = load("male_imputation_gap_estimates.csv");
    let v: HashMap<String, f64> = (0..t.len())
        .map(|i| (t.s(i, "name").to_string(), t.f(i, "value")))
        .collect();
    GapEstimates {
        eq1_coef: ["(Intercept)", "e0.1953", "Gprev", "e0", "e0d75"]
            .map(|n| v[&format!("eq1.{n}")]),
        eq1_sigma: v["eq1.sigma"],
        eq1_dof: v["eq1.dof"],
        eq2_gprev: v["eq2.Gprev"],
        eq2_sigma: v["eq2.sigma"],
        eq2_dof: None,
        n_eq1: 0,
        n_eq2: 0,
        e0d75_dropped: false,
        eq2_sigma_substituted: false,
        tlm_iterations: 0,
    }
}

fn outcome() -> HashMap<String, String> {
    let t = load("male_imputation_outcome.csv");
    (0..t.len())
        .map(|i| (t.s(i, "key").to_string(), t.s(i, "value").to_string()))
        .collect()
}

/// What `.do.jmale.predict` starts from: R's female e0 (observed and reconstructed), R's male
/// e0, the female trajectories and the gap estimates.
struct Case {
    codes: Vec<i64>,
    years: Vec<i32>,
    female: Vec<Vec<f64>>,
    male: Vec<Vec<f64>>,
    traj: Vec<CountryTrajectories>,
    est: GapEstimates,
}

impl Case {
    fn load() -> Case {
        let (codes, years, female) = matrix("male_imputation_female_data.csv");
        let (mcodes, myears, male) = matrix("male_imputation_male_data.csv");
        assert_eq!((&codes, &years), (&mcodes, &myears));
        assert_eq!(codes, [90001, 90002, 90004, 90006, 90003, 90007]);
        assert_eq!(
            *years.last().unwrap(),
            1958,
            "the present year is the last row"
        );
        let traj = trajectories("male_imputation_female_traj.csv", &codes);
        Case {
            codes,
            years,
            female,
            male,
            traj,
            est: estimates(),
        }
    }

    fn inputs(&self) -> Vec<MaleInputs<'_>> {
        (0..self.codes.len())
            .map(|k| MaleInputs {
                code: self.codes[k],
                female: &self.female[k],
                male: &self.male[k],
            })
            .collect()
    }

    fn predict(
        &self,
        n: usize,
        opts: &GapOptions,
    ) -> Result<(Vec<CountryTrajectories>, Vec<Vec<f64>>), GapError> {
        let inputs = self.inputs();
        predict_male(
            &self.years,
            self.years.len() - 1,
            &inputs[..n],
            &self.traj[..n],
            &self.est,
            opts,
            &mut RRng::set_seed(SEED),
        )
    }
}

/// Compares male trajectories with R's (`male_imputation_male_traj.csv`): bit for bit on Apple
/// Silicon; elsewhere within 1e-12 (the system's `log` and `exp` in R's gamma draws).
fn check_against_r(ours: &[CountryTrajectories]) -> usize {
    let t = load("male_imputation_male_traj.csv");
    let ours: HashMap<(i64, i32, usize), f64> = ours
        .iter()
        .flat_map(|c| {
            c.traj.iter().enumerate().flat_map(move |(ti, row)| {
                row.iter()
                    .enumerate()
                    .map(move |(j, &v)| ((c.code, c.years[ti], j + 1), v))
            })
        })
        .collect();
    let mut d = MaxDiff::default();
    for i in 0..t.len() {
        let key = (
            t.f(i, "country_code") as i64,
            t.f(i, "year") as i32,
            t.f(i, "traj") as usize,
        );
        if let Some(&v) = ours.get(&key) {
            d.add(i, v, t.f(i, "value"));
        }
    }
    d.check("male trajectories", if APPLE { 0.0 } else { 1e-12 });
    d.n
}

#[test]
fn the_male_projection_stops_where_bayeslife_stops() {
    let case = Case::load();
    let r = outcome();
    assert_eq!(r["jmale_error"], "missing value where TRUE/FALSE needed");
    assert_eq!(r["stopped_at"], "90002");
    assert_eq!(r["jmale_written"], "90001");
    let err = case
        .predict(case.codes.len(), &GapOptions::default())
        .expect_err("bayesLife's male projection stops");
    assert_eq!(
        err,
        GapError::ImputedBeyondProjection {
            code: 90002,
            imputed: r["years_to_fill"].parse().unwrap(),
            projected: r["projected_years"].parse().unwrap(),
        }
    );
    let msg = err.to_string();
    assert!(msg.contains(&r["jmale_error"]), "{msg}");
    assert!(msg.contains("impute_male_beyond_projection"), "{msg}");
    eprintln!("the male projection: {msg}");
    // the population before it, which bayesLife wrote, is bayesLife's: one year filled, within the
    // projection, with weight 1
    let (before, filled) = case.predict(1, &GapOptions::default()).unwrap();
    assert_eq!(check_against_r(&before), 3 * 50);
    assert!(!filled[0].iter().last().unwrap().is_nan());
}

#[test]
fn the_fix_fills_every_year_as_bayeslife_does_with_its_weights_extended() {
    let case = Case::load();
    let opts = GapOptions {
        impute_male_beyond_projection: true,
        ..GapOptions::default()
    };
    let (male, filled) = case.predict(case.codes.len(), &opts).unwrap();
    assert_eq!(check_against_r(&male), 6 * 3 * 50);
    // the male years filled before the present year
    let t = load("male_imputation_male_filled.csv");
    let mut d = MaxDiff::default();
    for i in 0..t.len() {
        let k = case
            .codes
            .iter()
            .position(|&c| c == t.f(i, "country_code") as i64)
            .unwrap();
        let y = case
            .years
            .iter()
            .position(|&y| y == t.f(i, "year") as i32)
            .unwrap();
        assert!(
            case.male[k][y].is_nan(),
            "a year filled is one R did not observe"
        );
        d.add(i, filled[k][y], t.f(i, "value"));
    }
    assert_eq!(d.n, 5);
    d.check("the male years filled", if APPLE { 0.0 } else { 1e-12 });
    // every other year is the data
    for k in 0..case.codes.len() {
        for y in 0..case.years.len() {
            let m = case.male[k][y];
            assert!(m.is_nan() || filled[k][y].to_bits() == m.to_bits());
        }
    }
}

#[test]
fn as_many_years_to_fill_as_projected_is_no_stop() {
    let mut case = Case::load();
    // 90002 observed to 1956: two years to fill, as many as the prediction projects
    let y = case.years.iter().position(|&y| y == 1956).unwrap();
    case.male[1][y] = 0.93 * case.female[1][y];
    let (male, _) = case
        .predict(case.codes.len(), &GapOptions::default())
        .expect("bayesLife goes on");
    assert_eq!(male.len(), 6);
    assert!(
        male.iter()
            .all(|c| c.traj.iter().all(|r| r.iter().all(|v| v.is_finite())))
    );
    // and so does a projection of one year only for 90001 (one year to fill), but not for 90002
    let short: Vec<CountryTrajectories> = case
        .traj
        .iter()
        .map(|c| CountryTrajectories {
            code: c.code,
            years: c.years[..2].to_vec(),
            traj: c.traj[..2].to_vec(),
            reconstructed: Vec::new(),
        })
        .collect();
    let inputs = case.inputs();
    let one = |n: usize| {
        predict_male(
            &case.years,
            case.years.len() - 1,
            &inputs[..n],
            &short[..n],
            &case.est,
            &GapOptions::default(),
            &mut RRng::set_seed(SEED),
        )
    };
    assert!(one(1).is_ok());
    assert_eq!(
        one(2).unwrap_err(),
        GapError::ImputedBeyondProjection {
            code: 90002,
            imputed: 2,
            projected: 1
        }
    );
}
