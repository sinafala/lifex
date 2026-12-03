//! The gap model against bayesLife on its bundled wpp2019 data: lifex's estimates against
//! `e0.jmale.estimate`, and, with R's estimates and R's generators, the female and then the male
//! trajectories of `e0.predict(seed = 13, predict.jmale = TRUE)`, draw by draw.

use lifex_core::data::{align, prepare};
use lifex_core::gap::{GapData, GapOptions, estimate};
use lifex_core::options::Options;
use lifex_io::{parse_r_number, read_e0_table};
use std::collections::HashMap;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

fn r_estimates() -> HashMap<String, f64> {
    let mut rdr = csv::Reader::from_path(fixture("gap_wpp2019_estimates.csv")).unwrap();
    rdr.records()
        .map(|r| {
            let r = r.unwrap();
            (r[0].to_string(), parse_r_number(&r[1]).unwrap())
        })
        .collect()
}

#[test]
fn gap_estimates_match_e0_jmale_estimate() {
    let opts = Options::annual();
    let pf = prepare(
        &read_e0_table(&fixture("wpp2019_e0F_annual.csv")).unwrap(),
        1950,
        2020,
        &opts,
    )
    .unwrap();
    let male = align(
        &read_e0_table(&fixture("wpp2019_e0M_annual.csv")).unwrap(),
        &pf,
    )
    .unwrap();
    let data = GapData {
        years: &pf.years,
        female: pf.e0[..pf.n_estimation]
            .iter()
            .map(|v| v.as_slice())
            .collect(),
        male: male[..pf.n_estimation]
            .iter()
            .map(|v| v.as_slice())
            .collect(),
    };
    let est = estimate(&data, &GapOptions::default()).unwrap();
    let r = r_estimates();
    let names = ["(Intercept)", "e0.1953", "Gprev", "e0", "e0d75"];
    let mut worst: f64 = 0.0;
    for (i, n) in names.iter().enumerate() {
        let rv = r[&format!("eq1.{n}")];
        let d = ((est.eq1_coef[i] - rv) / rv).abs();
        eprintln!(
            "eq1 {n:<12} lifex {:>22.15e}  R {:>22.15e}  rel {d:.1e}",
            est.eq1_coef[i], rv
        );
        worst = worst.max(d);
    }
    for (name, ours) in [
        ("eq1.sigma", est.eq1_sigma),
        ("eq1.dof", est.eq1_dof),
        ("eq2.sigma", est.eq2_sigma),
    ] {
        let rv = r[name];
        let d = ((ours - rv) / rv).abs();
        eprintln!("{name:<16} lifex {ours:>22.15e}  R {rv:>22.15e}  rel {d:.1e}");
        worst = worst.max(d);
    }
    eprintln!(
        "gap estimates: {} rows for equation 1, {} for equation 2; {} iterations; largest relative difference from R {worst:.1e}",
        est.n_eq1, est.n_eq2, est.tlm_iterations
    );
    assert!(worst < 1e-5, "largest relative difference {worst}");
    assert_eq!(
        est.eq2_sigma.to_bits(),
        r["eq2.sigma"].to_bits(),
        "equation 2's sigma is a plain mean"
    );
}

#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
#[test]
fn male_prediction_replays_e0_jmale_predict() {
    use lifex_core::dl::DlPars;
    use lifex_core::gap::{GapEstimates, MaleInputs, predict_male};
    use lifex_core::mcmc::COUNTRY_NAMES;
    use lifex_core::projection::{BoundCounts, ChainDraws, project_female, select_draws};
    use lifex_core::rrng::RRng;
    let opts = Options::annual();
    let pf = prepare(
        &read_e0_table(&fixture("wpp2019_e0F_annual.csv")).unwrap(),
        1950,
        2020,
        &opts,
    )
    .unwrap();
    let male = align(
        &read_e0_table(&fixture("wpp2019_e0M_annual.csv")).unwrap(),
        &pf,
    )
    .unwrap();
    let c = pf.n_countries();
    let mut omega = vec![0.0; 3];
    let mut countries: Vec<Vec<DlPars>> = vec![vec![[0.0; 6]; 3]; c];
    let mut rdr = csv::Reader::from_path(fixture("gap_wpp2019_chain.csv")).unwrap();
    for rec in rdr.records() {
        let r = rec.unwrap();
        let d = parse_r_number(&r[0]).unwrap() as usize - 1;
        let code = parse_r_number(&r[1]).unwrap();
        let v = parse_r_number(&r[3]).unwrap();
        if code.is_nan() {
            omega[d] = v;
        } else {
            let k = pf.codes.iter().position(|&x| x == code as i64).unwrap();
            let j = COUNTRY_NAMES.iter().position(|w| *w == &r[2]).unwrap();
            countries[k][d][j] = v;
        }
    }
    let chains = [ChainDraws {
        thin: 1,
        omega: &omega,
        countries: countries.iter().map(|v| v.as_slice()).collect(),
    }];
    let draws = select_draws(&chains, 0, Some(3)).unwrap();
    let mut rng = RRng::set_seed(13);
    let mut counts = BoundCounts::default();
    let fem = project_female(
        &pf,
        &chains,
        &draws,
        2030,
        opts.dl_p1,
        opts.dl_p2,
        None,
        &mut rng,
        &mut counts,
    )
    .unwrap();
    let r = r_estimates();
    let est = GapEstimates {
        eq1_coef: [
            r["eq1.(Intercept)"],
            r["eq1.e0.1953"],
            r["eq1.Gprev"],
            r["eq1.e0"],
            r["eq1.e0d75"],
        ],
        eq1_sigma: r["eq1.sigma"],
        eq1_dof: r["eq1.dof"],
        eq2_gprev: r["eq2.Gprev"],
        eq2_sigma: r["eq2.sigma"],
        eq2_dof: None,
        n_eq1: 0,
        n_eq2: 0,
        e0d75_dropped: false,
        eq2_sigma_substituted: false,
        tlm_iterations: 0,
    };
    // the female e0 with the projected medians of the years after the last observation
    let female_rec = lifex_core::projection::reconstructed_matrix(&pf, &fem);
    let inputs: Vec<MaleInputs> = (0..c)
        .map(|k| MaleInputs {
            code: pf.codes[k],
            female: &female_rec[k],
            male: &male[k],
        })
        .collect();
    let (mal, _) = predict_male(
        &pf.years,
        pf.years.len() - 1,
        &inputs,
        &fem,
        &est,
        &GapOptions::default(),
        &mut rng,
    )
    .unwrap();
    let mut ours: HashMap<(String, i64, i32, usize), f64> = HashMap::new();
    for (sex, set) in [("F", &fem), ("M", &mal)] {
        for ct in set.iter() {
            for (t, row) in ct.traj.iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    ours.insert((sex.to_string(), ct.code, ct.years[t], j + 1), v);
                }
            }
        }
    }
    let mut rdr = csv::Reader::from_path(fixture("gap_wpp2019_traj.csv")).unwrap();
    let mut n: HashMap<String, (usize, usize)> = HashMap::new();
    let mut first_bad: Option<String> = None;
    for rec in rdr.records() {
        let r = rec.unwrap();
        let key = (
            r[0].to_string(),
            parse_r_number(&r[1]).unwrap() as i64,
            parse_r_number(&r[2]).unwrap() as i32,
            parse_r_number(&r[3]).unwrap() as usize,
        );
        let v = parse_r_number(&r[4]).unwrap();
        let o = ours[&key];
        let e = n.entry(key.0.clone()).or_default();
        e.0 += 1;
        if o.to_bits() == v.to_bits() {
            e.1 += 1;
        } else if first_bad.is_none() {
            first_bad = Some(format!("{key:?}: lifex {o}, R {v}"));
        }
    }
    for (sex, (all, same)) in &n {
        eprintln!("replay, sex {sex}: {all} trajectory values, {same} bit-identical to R");
    }
    assert!(
        first_bad.is_none(),
        "first difference {}",
        first_bad.unwrap()
    );
}
