//! The female projection against bayesLife's `e0.predict` (scoping plan, section 6.1, "the
//! trajectory recursions"): from R's own chain (its 15-digit stored values), with R's generators
//! seeded as `e0.predict(seed = 9)`, the draws chosen (burn-in 100, nr.traj 40), the countries
//! whose data end before the present year, and every trajectory, against R.

#![cfg(all(target_os = "macos", target_arch = "aarch64"))]

use lifex_core::data::prepare;
use lifex_core::dl::DlPars;
use lifex_core::mcmc::{COUNTRY_NAMES, WORLD_NAMES};
use lifex_core::options::Options;
use lifex_core::projection::{BoundCounts, ChainDraws, project_female, select_draws};
use lifex_core::rrng::RRng;
use lifex_io::{parse_r_number, read_e0_table};
use std::collections::HashMap;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

#[test]
fn projection_reproduces_bayeslifes_e0_predict() {
    let table = read_e0_table(&fixture("synth_e0.csv")).unwrap();
    let opts = Options::annual();
    let p = prepare(&table, 1905, 1958, &opts).unwrap();
    // R's chain, as its prediction reads it back from the 15-digit text files
    let mut omega = vec![0.0; 200];
    let mut countries: Vec<Vec<DlPars>> = vec![vec![[0.0; 6]; 200]; p.n_countries()];
    let mut rdr = csv::Reader::from_path(fixture("replay_synth.csv")).unwrap();
    for rec in rdr.records() {
        let r = rec.unwrap();
        let d = parse_r_number(&r[0]).unwrap() as usize - 1;
        let code = parse_r_number(&r[1]).unwrap();
        let v = parse_r_number(&r[3]).unwrap();
        if code.is_nan() {
            if &r[2] == WORLD_NAMES[12] {
                omega[d] = v;
            }
        } else {
            let c = p.codes.iter().position(|&x| x == code as i64).unwrap();
            let j = COUNTRY_NAMES.iter().position(|w| *w == &r[2]).unwrap();
            countries[c][d][j] = v;
        }
    }
    let chain = ChainDraws {
        thin: 1,
        omega: &omega,
        countries: countries.iter().map(|v| v.as_slice()).collect(),
    };
    let chains = [chain];
    let draws = select_draws(&chains, 100, Some(40)).unwrap();
    assert_eq!(
        draws.len(),
        50,
        "bayesLife thins nr.traj = 40 to 50 draws here"
    );
    let mut rng = RRng::set_seed(9);
    let mut counts = BoundCounts::default();
    let out = project_female(
        &p,
        &chains,
        &draws,
        1988,
        opts.dl_p1,
        opts.dl_p2,
        None,
        &mut rng,
        &mut counts,
    )
    .unwrap();
    let ours: HashMap<(i64, i32, usize), f64> = out
        .iter()
        .flat_map(|c| {
            c.traj.iter().enumerate().flat_map(move |(t, row)| {
                row.iter()
                    .enumerate()
                    .map(move |(j, &v)| ((c.code, c.years[t], j + 1), v))
            })
        })
        .collect();
    let mut rdr = csv::Reader::from_path(fixture("predict_synth.csv")).unwrap();
    let (mut n, mut identical, mut worst) = (0, 0, 0.0f64);
    for rec in rdr.records() {
        let r = rec.unwrap();
        let key = (
            parse_r_number(&r[0]).unwrap() as i64,
            parse_r_number(&r[1]).unwrap() as i32,
            parse_r_number(&r[2]).unwrap() as usize,
        );
        let v = parse_r_number(&r[3]).unwrap();
        let o = ours[&key];
        if o.to_bits() == v.to_bits() {
            identical += 1;
        }
        worst = worst.max(((o - v) / v).abs());
        n += 1;
    }
    assert_eq!(n, ours.len());
    eprintln!(
        "projection: {n} trajectory values, {identical} bit-identical to R, largest relative difference {worst:.2e}"
    );
    assert!(worst < 1e-12, "largest relative difference {worst}");
    // the reconstructed years of the countries whose data end before 1958
    let mut rdr = csv::Reader::from_path(fixture("predict_synth_reconstructed.csv")).unwrap();
    let mut checked = 0;
    for rec in rdr.records() {
        let r = rec.unwrap();
        let code = parse_r_number(&r[0]).unwrap() as i64;
        let year = parse_r_number(&r[1]).unwrap() as i32;
        let v = parse_r_number(&r[2]).unwrap();
        let c = out.iter().find(|c| c.code == code).unwrap();
        if let Some(&(_, m)) = c.reconstructed.iter().find(|(y, _)| *y == year) {
            assert!(
                ((m - v) / v).abs() < 1e-12,
                "{code} {year}: lifex {m}, R {v}"
            );
            checked += 1;
        }
    }
    eprintln!("projection: {checked} reconstructed medians identical to R's");
    assert!(checked > 0);
}
