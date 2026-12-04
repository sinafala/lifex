//! The Raftery-Lewis diagnostic against R (fixtures from `fixtures/make_fixtures_raftery.R`):
//! coda's `raftery.diag` on fixed series, and bayesLife's `e0.diagnose` (bayesTFR's
//! `.do.diagnose` and `tfr.raftery.diag`) on a short run of the annual model, with the errors R
//! gives (bayesTFR issue #15).

mod common;
use common::{MaxDiff, load, num};
use lifex_core::mcmc::{COUNTRY_NAMES, Draws, WORLD_NAMES};
use lifex_core::raftery::{
    DiagnoseError, RafteryOptions, RlError, e0_diagnose, quantile7, raftery_diag, signif,
};
use std::collections::HashMap;

fn opt(v: Option<i32>) -> f64 {
    v.map(f64::from).unwrap_or(f64::NAN)
}

#[test]
fn raftery_diag_matches_coda() {
    let s = load("raftery_series.csv");
    let mut series: HashMap<String, Vec<f64>> = HashMap::new();
    for i in 0..s.len() {
        series
            .entry(s.s(i, "id").to_string())
            .or_default()
            .push(s.f(i, "x"));
    }
    let t = load("raftery_diag.csv");
    let mut m = MaxDiff::default();
    let (mut n_err, mut n_na) = (0, 0);
    for i in 0..t.len() {
        let x = &series[t.s(i, "id")];
        let res = raftery_diag(x, t.f(i, "thin"), t.f(i, "q"), t.f(i, "r"), 0.95, 0.001);
        if t.s(i, "error") == "TRUE" {
            match res {
                Err(RlError::TooShort { nmin, .. }) => assert_eq!(nmin as f64, t.f(i, "Nmin")),
                other => panic!("row {i}: {other:?}"),
            }
            n_err += 1;
            continue;
        }
        let r = res.unwrap_or_else(|e| panic!("row {i}: {e}"));
        if r.m.is_none() {
            n_na += 1;
        }
        m.add(i, opt(r.m), t.f(i, "M"));
        m.add(i, opt(r.n), t.f(i, "N"));
        m.add(i, r.nmin as f64, t.f(i, "Nmin"));
        m.add(i, r.i.unwrap_or(f64::NAN), t.f(i, "I"));
    }
    eprintln!("{} cases: {n_err} too short, {n_na} with NA", t.len());
    m.check("raftery.diag M, N, Nmin, I", 0.0);
}

#[test]
fn quantile_and_signif_match_r() {
    // R 4.5.3: sprintf("%.17g", quantile(c(3, 1, 2, 2, 5), c(0.025, 0.5, 0.975)))
    let x = [3.0, 1.0, 2.0, 2.0, 5.0];
    assert_eq!(quantile7(&x, 0.025), num("1.1000000000000001"));
    assert_eq!(quantile7(&x, 0.5), 2.0);
    assert_eq!(quantile7(&x, 0.975), num("4.8000000000000007"));
    // signif(3.14159, 3), signif(12345, 3), signif(0.0012345, 3), signif(2.5, 1),
    // signif(1.2345e-7, 4), signif(98765.4321, 2)
    assert_eq!(signif(num("3.14159"), 3), num("3.1400000000000001"));
    assert_eq!(signif(12345.0, 3), 12300.0);
    assert_eq!(signif(0.0012345, 3), 0.00123);
    assert_eq!(signif(2.5, 1), 2.0);
    assert_eq!(signif(1.2345e-7, 4), num("1.2340000000000001e-07"));
    assert_eq!(signif(98765.4321, 2), 99000.0);
}

/// The fixture's three chains as lifex's `Draws`, and the countries' codes.
fn chains() -> (Vec<Draws>, Vec<i64>) {
    let meta = load("raftery_chains_meta.csv");
    let codes: Vec<i64> = meta
        .s(0, "codes")
        .split(';')
        .map(|c| c.parse().unwrap())
        .collect();
    let t = load("raftery_chains.csv");
    let mut out = Vec::new();
    for c in 0..meta.len() {
        let thin = meta.f(c, "thin") as u64;
        let length = meta.f(c, "length") as usize;
        let rows: Vec<usize> = (0..t.len())
            .filter(|&i| t.s(i, "chain") == (c + 1).to_string())
            .collect();
        assert_eq!(rows.len(), length);
        let mut d = Draws {
            n_countries: codes.len(),
            ..Default::default()
        };
        for (k, &i) in rows.iter().enumerate() {
            d.iters.push(if k == 0 { 1 } else { k as u64 * thin });
            let mut w = [0.0; 13];
            for (p, name) in WORLD_NAMES.iter().enumerate() {
                w[p] = t.f(i, name);
            }
            d.world.push(w);
            for code in &codes {
                let mut pars = [0.0; 6];
                for (p, name) in COUNTRY_NAMES.iter().enumerate() {
                    pars[p] = t.f(i, &format!("{name}_c{code}"));
                }
                d.countries.push(pars);
            }
        }
        assert_eq!(*d.iters.last().unwrap(), meta.f(c, "finished_iter") as u64);
        out.push(d);
    }
    (out, codes)
}

#[test]
fn e0_diagnose_matches_bayeslife() {
    let (draws, codes) = chains();
    let refs: Vec<&Draws> = draws.iter().collect();
    let t = load("raftery_e0diag.csv");
    let tn = load("raftery_e0diag_n.csv");
    let mut d_status = MaxDiff::default();
    let mut d_med = MaxDiff::default();
    let mut d_chain = MaxDiff::default();
    for i in 0..t.len() {
        if t.s(i, "case") != "run" {
            continue;
        }
        let (burnin, thin) = (t.f(i, "burnin") as u64, t.f(i, "thin") as u64);
        let res = e0_diagnose(&refs, &codes, burnin, thin, &RafteryOptions::default());
        let err = t.s(i, "error");
        if !err.is_empty() {
            let e = res.expect_err(err);
            assert_eq!(e.to_string(), err, "burnin {burnin}, thin {thin}");
            eprintln!("burnin {burnin}, thin {thin}: the same error as R: {err}");
            continue;
        }
        let d = res.unwrap();
        assert_eq!(d.green, t.s(i, "green") == "TRUE");
        d_status.add(i, d.iter_needed, t.f(i, "iter_needed"));
        d_status.add(i, d.iter_total as f64, t.f(i, "iter_total"));
        d_status.add(i, d.use_nr_traj as f64, t.f(i, "use_nr_traj"));
        eprintln!(
            "burnin {burnin}, thin {thin}: green {}, iter.needed {} ({} parameters not converged)",
            d.green,
            d.iter_needed,
            d.not_converged.len()
        );
        // medians: the world parameters by name, the country parameters by kind
        let mut med: HashMap<(String, usize), (f64, f64)> = HashMap::new();
        for p in &d.world {
            for q in 0..2 {
                med.insert((p.name.clone(), q), (p.n_median[q], p.burnin_median[q]));
            }
        }
        for (name, n) in &d.country_n_median {
            for (q, v) in n.iter().enumerate() {
                med.insert((name.clone(), q), (*v, f64::NAN));
            }
        }
        // each chain's N
        let mut per_chain: HashMap<(String, usize, usize), f64> = HashMap::new();
        for p in d.world.iter().chain(&d.countries) {
            for (c, n) in p.n.iter().enumerate() {
                for (q, v) in n.iter().enumerate() {
                    per_chain.insert((p.name.clone(), c + 1, q), *v);
                }
            }
        }
        for j in 0..tn.len() {
            if tn.s(j, "case") != "run"
                || tn.f(j, "burnin") as u64 != burnin
                || tn.f(j, "thin") as u64 != thin
            {
                continue;
            }
            let q = if num(tn.s(j, "q")) < 0.5 { 0 } else { 1 };
            let name = tn.s(j, "name").to_string();
            match tn.s(j, "kind") {
                "median" => {
                    if let Some(&(n, m)) = med.get(&(name.clone(), q)) {
                        d_med.add(j, n, tn.f(j, "N"));
                        if tn.s(j, "part") == "country.independent" {
                            d_med.add(j, m, tn.f(j, "M"));
                        }
                    }
                }
                _ => {
                    let c = tn.f(j, "chain") as usize;
                    if let Some(&v) = per_chain.get(&(name.clone(), c, q)) {
                        d_chain.add(j, v, tn.f(j, "N"));
                    }
                }
            }
        }
    }
    d_status.check("e0.diagnose iter.needed, iter.total, use.nr.traj", 0.0);
    assert!(d_med.n > 0 && d_chain.n > 0);
    d_med.check("e0.diagnose Nmedian and burnin", 0.0);
    d_chain.check("e0.diagnose N per chain", 0.0);
}

#[test]
fn bayestfr_15_constant_parameter_and_short_chains() {
    let (mut draws, codes) = chains();
    // lambda.k constant in chain 2, as the fixture made it
    let lk = WORLD_NAMES.iter().position(|n| *n == "lambda.k").unwrap();
    let v0 = draws[1].world[0][lk];
    for w in &mut draws[1].world {
        w[lk] = v0;
    }
    let refs: Vec<&Draws> = draws.iter().collect();
    let t = load("raftery_e0diag.csv");
    let row = (0..t.len())
        .find(|&i| t.s(i, "case") == "lambda_k_constant_in_chain_2")
        .unwrap();
    let e = e0_diagnose(&refs, &codes, 400, 4, &RafteryOptions::default()).unwrap_err();
    assert_eq!(e, DiagnoseError::DifferentVariables);
    assert_eq!(e.to_string(), t.s(row, "error"));
    // the fix: lambda.k dropped from every chain, and reported
    let fixed = RafteryOptions {
        fix_bayestfr_15: true,
        ..Default::default()
    };
    let d = e0_diagnose(&refs, &codes, 400, 4, &fixed).unwrap();
    assert_eq!(d.constant, vec!["lambda.k".to_string()]);
    assert!(d.world.iter().all(|p| p.name != "lambda.k"));
    assert_eq!(d.world.len(), 12);
    // short chains: R's "Problem in e0.raftery.diag", or the reason with the fix
    let (draws, _) = chains();
    let refs: Vec<&Draws> = draws.iter().collect();
    assert_eq!(
        e0_diagnose(&refs, &codes, 400, 8, &RafteryOptions::default()).unwrap_err(),
        DiagnoseError::Problem
    );
    match e0_diagnose(&refs, &codes, 400, 8, &fixed).unwrap_err() {
        DiagnoseError::TooShort { nmin, niter } => assert_eq!((nmin, niter), (600, 350)),
        other => panic!("{other:?}"),
    }
}
