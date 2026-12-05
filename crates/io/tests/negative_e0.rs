//! A prediction in which one population's female trajectories fall below e0 0 in the year before
//! the last, against bayesLife (`fixtures/make_fixtures_negative.R`, case P: the synthetic file
//! with population 90099 added, its e0 falling to about 0.5 in 1958; R's chain of 200 iterations;
//! `e0.predict(end.year = 1960, burnin = 100, nr.traj = 40, seed = 9)` with the male projection).
//! In R, 17 of 90099's last years are NaN with as many warnings "NAs produced", the prediction goes
//! on (the populations after 90099 are projected from the same random stream), and the male
//! projection stops at 90099 ("missing value where TRUE/FALSE needed"), after writing 90001's and
//! 90002's.  lifex, from R's chain with R's generator, does the same; with the fix
//! `stop_negative_e0` it stops in the female projection.

use lifex_core::data::{align, prepare};
use lifex_core::dl::DlPars;
use lifex_core::gap::{GapError, GapEstimates, GapOptions, MaleInputs, predict_male};
use lifex_core::mcmc::COUNTRY_NAMES;
use lifex_core::options::Options;
use lifex_core::projection::{
    BoundCounts, ChainDraws, CountryTrajectories, ProjectionError, TrajectorySettings,
    project_female, project_female_with, reconstructed_matrix, select_draws,
};
use lifex_core::rrng::RRng;
use lifex_io::{parse_r_number, read_e0_table};
use std::collections::HashMap;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

fn rows(name: &str) -> Vec<Vec<String>> {
    csv::Reader::from_path(fixture(name))
        .unwrap()
        .records()
        .map(|r| r.unwrap().iter().map(String::from).collect())
        .collect()
}

fn num(s: &str) -> f64 {
    parse_r_number(s).unwrap()
}

/// Equal to R's value: bit for bit on Apple Silicon, where lifex reproduces R's arithmetic;
/// elsewhere within 1e-12 (the system's `exp` and `log` may differ in the last bit), NaN where R's
/// is NaN.
fn same(a: f64, b: f64) -> bool {
    if a.is_nan() || b.is_nan() {
        return a.is_nan() && b.is_nan();
    }
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        a.to_bits() == b.to_bits()
    } else {
        (a - b).abs() <= 1e-12 * b.abs().max(1.0)
    }
}

/// The run's data, R's chain and the draws `e0.predict(burnin = 100, nr.traj = 40)` uses.
struct Case {
    prepared: lifex_core::data::Prepared,
    omega: Vec<f64>,
    countries: Vec<Vec<DlPars>>,
    opts: Options,
}

impl Case {
    fn load() -> Case {
        let opts = Options::annual();
        let prepared = prepare(
            &read_e0_table(&fixture("negative_e0.csv")).unwrap(),
            1905,
            1958,
            &opts,
        )
        .unwrap();
        assert_eq!(
            prepared.codes,
            [90001, 90002, 90099, 90004, 90006, 90003, 90007],
            "R's populations in R's order"
        );
        let mut omega = Vec::new();
        let mut countries: Vec<Vec<DlPars>> = vec![Vec::new(); prepared.n_countries()];
        for r in rows("negative_chain.csv") {
            let d = num(&r[1]) as usize - 1;
            let code = num(&r[2]);
            let v = num(&r[4]);
            if code.is_nan() {
                if r[3] == "omega" {
                    omega.resize(omega.len().max(d + 1), 0.0);
                    omega[d] = v;
                }
            } else {
                let k = prepared
                    .codes
                    .iter()
                    .position(|&c| c == code as i64)
                    .unwrap();
                let x = &mut countries[k];
                x.resize(x.len().max(d + 1), [0.0; 6]);
                x[d][COUNTRY_NAMES.iter().position(|w| *w == r[3]).unwrap()] = v;
            }
        }
        Case {
            prepared,
            omega,
            countries,
            opts,
        }
    }

    fn chains(&self) -> [ChainDraws<'_>; 1] {
        [ChainDraws {
            thin: 1,
            omega: &self.omega,
            countries: self.countries.iter().map(|v| v.as_slice()).collect(),
        }]
    }
}

/// The values of a projection by (country, year, trajectory).
fn by_key(out: &[CountryTrajectories]) -> HashMap<(i64, i32, usize), f64> {
    out.iter()
        .flat_map(|c| {
            c.traj.iter().enumerate().flat_map(move |(t, row)| {
                row.iter()
                    .enumerate()
                    .map(move |(j, &v)| ((c.code, c.years[t], j + 1), v))
            })
        })
        .collect()
}

fn r_outcome() -> HashMap<String, String> {
    rows("negative_outcome.csv")
        .into_iter()
        .map(|r| (r[0].clone(), r[1].clone()))
        .collect()
}

#[test]
fn nan_last_years_are_bayeslifes_and_the_male_projection_stops_where_r_stops() {
    let case = Case::load();
    let chains = case.chains();
    let draws = select_draws(&chains, 100, Some(40)).unwrap();
    let mut rng = RRng::set_seed(9);
    let mut counts = BoundCounts::default();
    let female = project_female(
        &case.prepared,
        &chains,
        &draws,
        1960,
        case.opts.dl_p1,
        case.opts.dl_p2,
        None,
        &mut rng,
        &mut counts,
    )
    .expect("bayesLife's default goes on");
    // every trajectory value R's (the populations after 90099 included: a NaN year draws nothing)
    let ours = by_key(&female);
    let r = rows("negative_predict.csv");
    assert_eq!(r.len(), ours.len());
    let (mut nan, mut identical) = (0, 0);
    for row in &r {
        let key = (
            num(&row[0]) as i64,
            num(&row[1]) as i32,
            num(&row[2]) as usize,
        );
        let (o, v) = (ours[&key], num(&row[3]));
        assert!(same(o, v), "{key:?}: lifex {o:e}, R {v:e}");
        identical += usize::from(o.to_bits() == v.to_bits());
        if v.is_nan() {
            assert_eq!((key.0, key.1), (90099, 1960));
            nan += 1;
        }
    }
    let ro = r_outcome();
    assert_eq!(nan.to_string(), ro["nan_values"]);
    assert_eq!(counts.nan.to_string(), ro["nan_warnings"], "R's warnings");
    // the medians of the years before the present year
    let rec = reconstructed_matrix(&case.prepared, &female);
    let mut n_rec = 0;
    for row in rows("negative_predict_reconstructed.csv") {
        let (code, year, v) = (num(&row[0]) as i64, num(&row[1]) as i32, num(&row[2]));
        let k = case.prepared.codes.iter().position(|&c| c == code).unwrap();
        let t = case.prepared.years.iter().position(|&y| y == year).unwrap();
        assert!(same(rec[k][t], v), "reconstructed {code} {year}");
        n_rec += 1;
    }
    eprintln!(
        "{} trajectory values ({nan} NaN) and {n_rec} reconstructed values equal to R's, {identical} \
         bit-identical; {} NaN years counted",
        r.len(),
        counts.nan
    );
    // the male projection, in the same stream as in e0.predict: R stopped at 90099, the first
    // population with a NaN year, after writing the male trajectories of those before it
    let est_rows: HashMap<String, f64> = rows("negative_gap_estimates.csv")
        .into_iter()
        .map(|r| (r[0].clone(), num(&r[1])))
        .collect();
    let est = GapEstimates {
        eq1_coef: ["(Intercept)", "e0.1953", "Gprev", "e0", "e0d75"]
            .map(|n| est_rows[&format!("eq1.{n}")]),
        eq1_sigma: est_rows["eq1.sigma"],
        eq1_dof: est_rows["eq1.dof"],
        eq2_gprev: est_rows["eq2.Gprev"],
        eq2_sigma: est_rows["eq2.sigma"],
        eq2_dof: None,
        n_eq1: 0,
        n_eq2: 0,
        e0d75_dropped: false,
        eq2_sigma_substituted: false,
        tlm_iterations: 0,
    };
    let male = align(
        &read_e0_table(&fixture("negative_male_e0.csv")).unwrap(),
        &case.prepared,
    )
    .unwrap();
    let inputs: Vec<MaleInputs> = (0..case.prepared.n_countries())
        .map(|k| MaleInputs {
            code: case.prepared.codes[k],
            female: &rec[k],
            male: &male[k],
        })
        .collect();
    assert_eq!(ro["jmale_error"], "missing value where TRUE/FALSE needed");
    assert_eq!(ro["jmale_written"], "90001;90002");
    let err = predict_male(
        &case.prepared.years,
        case.prepared.years.len() - 1,
        &inputs,
        &female,
        &est,
        &GapOptions::default(),
        &mut rng,
    )
    .expect_err("bayesLife's male projection stops");
    match &err {
        GapError::FemaleNaN(at) => {
            assert!(at.starts_with(" in population 90099's trajectory "), "{at}");
            assert!(at.ends_with(", year 1960"), "{at}");
        }
        other => panic!("{other}"),
    }
    eprintln!("the male projection: {err}");
    // the populations before 90099 project without a stop
    let before: Vec<MaleInputs> = inputs
        .iter()
        .take(2)
        .map(|i| MaleInputs {
            code: i.code,
            female: i.female,
            male: i.male,
        })
        .collect();
    predict_male(
        &case.prepared.years,
        case.prepared.years.len() - 1,
        &before,
        &female[..2],
        &est,
        &GapOptions::default(),
        &mut RRng::set_seed(1),
    )
    .expect("90001 and 90002");
}

#[test]
fn the_fix_stop_negative_e0_stops_the_female_projection() {
    let case = Case::load();
    let chains = case.chains();
    let draws = select_draws(&chains, 100, Some(40)).unwrap();
    let settings = TrajectorySettings {
        stop_negative_e0: true,
        ..TrajectorySettings::new(case.opts.dl_p1, case.opts.dl_p2)
    };
    let mut counts = BoundCounts::default();
    let err = project_female_with(
        &case.prepared,
        &chains,
        &draws,
        1960,
        &settings,
        &mut RRng::set_seed(9),
        &mut counts,
    )
    .expect_err("the fix stops");
    match err {
        ProjectionError::OutsideSpreadTable { code, value } => {
            assert_eq!(code, 90099);
            assert!(value < 0.0);
        }
        other => panic!("{other}"),
    }
    assert_eq!(counts.nan, 0);
    // the default through project_female_with is project_female's
    let mut c1 = BoundCounts::default();
    let a = project_female_with(
        &case.prepared,
        &chains,
        &draws,
        1960,
        &TrajectorySettings::new(case.opts.dl_p1, case.opts.dl_p2),
        &mut RRng::set_seed(9),
        &mut c1,
    )
    .unwrap();
    assert_eq!(c1.nan, 17);
    let b = by_key(&a);
    for (k, v) in by_key(
        &project_female(
            &case.prepared,
            &chains,
            &draws,
            1960,
            case.opts.dl_p1,
            case.opts.dl_p2,
            None,
            &mut RRng::set_seed(9),
            &mut BoundCounts::default(),
        )
        .unwrap(),
    ) {
        assert_eq!(v.to_bits(), b[&k].to_bits());
    }
}
