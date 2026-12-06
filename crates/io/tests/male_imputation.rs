//! The male projection of `fixtures/make_fixtures_male_imputation.R` (case M) from the files as
//! lifex reads them: the synthetic female file prepared as `run.e0.mcmc` prepares it, and the male
//! file aligned to the run as `e0.jmale.predict` reads it (90001's male e0 ends in 1957, 90002's in
//! 1955; the present year is 1958 and the prediction projects two years).  bayesLife stops at 90002
//! ("missing value where TRUE/FALSE needed"), because it weights the male years it fills before the
//! present year by one value per projected year; lifex stops there too, and with the fix
//! `impute_male_beyond_projection` gives the male trajectories bayesLife computes with its weights
//! extended to every year it fills.

use lifex_core::data::{align, prepare};
use lifex_core::gap::{GapError, GapEstimates, GapOptions, MaleInputs, predict_male};
use lifex_core::options::Options;
use lifex_core::projection::{CountryTrajectories, reconstructed_matrix};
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

/// Equal to R's value: bit for bit on Apple Silicon; elsewhere within 1e-12 (the system's `log`
/// and `exp` in R's gamma draws); NaN where R's is NaN.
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

/// R's (country, year) values of a fixture written by population and year.
fn by_year(name: &str) -> HashMap<(i64, i32), f64> {
    rows(name)
        .into_iter()
        .map(|r| ((num(&r[0]) as i64, num(&r[1]) as i32), num(&r[2])))
        .collect()
}

#[test]
fn lifex_reads_the_files_as_bayeslife_and_stops_where_it_stops() {
    let opts = Options::annual();
    let prepared = prepare(
        &read_e0_table(&fixture("synth_e0.csv")).unwrap(),
        1905,
        1958,
        &opts,
    )
    .unwrap();
    assert_eq!(prepared.codes, [90001, 90002, 90004, 90006, 90003, 90007]);
    // the male file aligned to the run is bayesLife's male matrix, missing years included
    let male = align(
        &read_e0_table(&fixture("male_imputation_male_e0.csv")).unwrap(),
        &prepared,
    )
    .unwrap();
    let r_male = by_year("male_imputation_male_data.csv");
    let r_female = by_year("male_imputation_female_data.csv");
    assert_eq!(r_male.len(), prepared.n_countries() * prepared.years.len());
    for (k, &code) in prepared.codes.iter().enumerate() {
        for (t, &year) in prepared.years.iter().enumerate() {
            assert!(
                same(male[k][t], r_male[&(code, year)]),
                "male {code} {year}"
            );
        }
    }
    // R's female prediction, with its medians in the years between a population's last
    // observation and the present year
    let mut traj: HashMap<(i64, i32, usize), f64> = HashMap::new();
    let mut ntraj = 0;
    for r in rows("male_imputation_female_traj.csv") {
        let j = num(&r[2]) as usize;
        ntraj = ntraj.max(j);
        traj.insert((num(&r[0]) as i64, num(&r[1]) as i32, j), num(&r[3]));
    }
    let female: Vec<CountryTrajectories> = prepared
        .codes
        .iter()
        .enumerate()
        .map(|(k, &code)| CountryTrajectories {
            code,
            years: vec![1958, 1959, 1960],
            traj: [1958, 1959, 1960]
                .iter()
                .map(|&y| (1..=ntraj).map(|j| traj[&(code, y, j)]).collect())
                .collect(),
            reconstructed: prepared
                .years
                .iter()
                .enumerate()
                .filter(|&(t, _)| prepared.e0[k][t].is_nan())
                .map(|(_, &y)| (y, r_female[&(code, y)]))
                .collect(),
        })
        .collect();
    let frec = reconstructed_matrix(&prepared, &female);
    for (k, &code) in prepared.codes.iter().enumerate() {
        for (t, &year) in prepared.years.iter().enumerate() {
            assert!(
                same(frec[k][t], r_female[&(code, year)]),
                "female {code} {year}"
            );
        }
    }
    let est_rows: HashMap<String, f64> = rows("male_imputation_gap_estimates.csv")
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
    let inputs: Vec<MaleInputs> = (0..prepared.n_countries())
        .map(|k| MaleInputs {
            code: prepared.codes[k],
            female: &frec[k],
            male: &male[k],
        })
        .collect();
    let run = |opts: &GapOptions| {
        predict_male(
            &prepared.years,
            prepared.years.len() - 1,
            &inputs,
            &female,
            &est,
            opts,
            &mut RRng::set_seed(21),
        )
    };
    let outcome: HashMap<String, String> = rows("male_imputation_outcome.csv")
        .into_iter()
        .map(|r| (r[0].clone(), r[1].clone()))
        .collect();
    match run(&GapOptions::default()).expect_err("bayesLife stops") {
        e @ GapError::ImputedBeyondProjection { code, .. } => {
            assert_eq!(code.to_string(), outcome["stopped_at"]);
            assert!(e.to_string().contains(&outcome["jmale_error"]));
        }
        other => panic!("{other}"),
    }
    let fixed = GapOptions {
        impute_male_beyond_projection: true,
        ..GapOptions::default()
    };
    let (mt, _) = run(&fixed).expect("the fix fills every year");
    let r = rows("male_imputation_male_traj.csv");
    let mut identical = 0;
    for row in &r {
        let (code, year, j) = (
            num(&row[0]) as i64,
            num(&row[1]) as i32,
            num(&row[2]) as usize,
        );
        let c = mt.iter().find(|c| c.code == code).unwrap();
        let t = c.years.iter().position(|&y| y == year).unwrap();
        let (o, v) = (c.traj[t][j - 1], num(&row[3]));
        assert!(same(o, v), "{code} {year} {j}: lifex {o:e}, R {v:e}");
        identical += usize::from(o.to_bits() == v.to_bits());
    }
    assert_eq!(r.len(), 900);
    eprintln!(
        "{} male trajectory values with the fix, {identical} bit-identical to bayesLife's with its \
         weights extended",
        r.len()
    );
}
