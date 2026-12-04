//! The gap model's numerical pieces against R (fixtures from `fixtures/make_fixtures_nlm.R`):
//! R's `lgamma`, `nlm` on test functions (every evaluation, in order), `lm.fit` and `lm.wfit`,
//! and hett's `tlm` iteration by iteration with every evaluation of `dof.profile`.
//!
//! On Apple Silicon (R's arm64 build) the values must be bit-identical.  Elsewhere the system's
//! `log`, `exp` and `pow` may differ from Apple's in the last bit, and `nlm`'s finite
//! differences amplify that, so the comparison allows a small relative difference and skips the
//! evaluation-by-evaluation checks.

// indices mirror the R fixtures' columns
#![allow(clippy::needless_range_loop)]

mod common;

use common::{MaxDiff, load, num};
use lifex_core::gap::{TlmTrace, tlm_traced};
use lifex_core::nlm::{NlmOptions, nlm};
use lifex_core::nmath::{gammafn_small, lgammafn};
use lifex_core::rlinalg::{lm_fit, lm_wfit};
use std::hint::black_box;

const APPLE: bool = cfg!(all(target_os = "macos", target_arch = "aarch64"));

fn tol(elsewhere: f64) -> f64 {
    if APPLE { 0.0 } else { elsewhere }
}

#[test]
fn lgamma_matches_r() {
    let t = load("nmath_lgamma.csv");
    let (mut lg, mut g) = (MaxDiff::default(), MaxDiff::default());
    for i in 0..t.len() {
        let x = t.f(i, "x");
        lg.add(i, lgammafn(x), t.f(i, "lgamma"));
        if x <= 10.0 {
            g.add(i, gammafn_small(x), t.f(i, "gamma"));
        }
    }
    lg.check("lgamma", tol(1e-14));
    g.check("gamma (x <= 10)", tol(1e-14));
}

/// The test functions of the fixture script, with R's order of operations (`x^2` is `x * x`
/// in R; other powers call `pow`).
fn test_function(name: &str) -> fn(&[f64]) -> f64 {
    match name {
        "rosenbrock" => |x| {
            let t = x[1] - x[0] * x[0];
            let u = 1.0 - x[0];
            100.0 * (t * t) + u * u
        },
        "quad3" => |x| {
            0.5 * (4.0 * x[0] * x[0]
                + 3.0 * x[1] * x[1]
                + 2.0 * x[2] * x[2]
                + 2.0 * x[0] * x[1]
                + x[0] * x[2]
                + 0.4 * x[1] * x[2])
                - (x[0] + 2.0 * x[1] - x[2])
        },
        "logsq" => |x| {
            let l = x[0].ln();
            100.0 * (l * l)
        },
        "at_min" => |x| {
            let t = x[0] - 1.0;
            t * t
        },
        "kink" => |x| (x[0] - 0.3).abs() + 0.1 * (x[0] * x[0]),
        "expo" => |x| x[0].exp() - 2.0 * x[0] + 0.5 * x[1].powf(black_box(4.0)) + x[0] * x[1],
        "central" => |x| (x[0] - 1.0).abs(),
        "code3" => |x| (x[0] - 1.0).abs() + 0.5 * (x[0] - 1.0000001).abs(),
        "nonfinite" => |x| (x[0] - 1.0).abs() + (x[1] + x[0] - 2.0).abs(),
        _ => panic!("unknown test function {name}"),
    }
}

#[test]
fn nlm_matches_r_on_test_functions() {
    let res = load("nlm_tests.csv");
    let evals = load("nlm_tests_evals.csv");
    let mut all = MaxDiff::default();
    let mut ev_all = MaxDiff::default();
    for i in 0..res.len() {
        let name = res.s(i, "name").to_string();
        let n = res.f(i, "n") as usize;
        let start: Vec<f64> = (1..=n).map(|j| res.f(i, &format!("start{j}"))).collect();
        let fun = test_function(&name);
        let mut seen: Vec<Vec<f64>> = Vec::new();
        let mut f = |x: &[f64]| {
            let v = fun(x);
            let mut row = x.to_vec();
            row.push(v);
            seen.push(row);
            v
        };
        let out = nlm(&mut f, &start, &NlmOptions::default());
        let rows: Vec<usize> = (0..evals.len())
            .filter(|&k| evals.s(k, "name") == name)
            .collect();
        let compare_evals = |seen: &[Vec<f64>], ev_all: &mut MaxDiff| {
            assert_eq!(seen.len(), rows.len(), "{name}: number of evaluations");
            for (k, &row) in rows.iter().enumerate() {
                for j in 0..n {
                    ev_all.add(row, seen[k][j], evals.f(row, &format!("x{}", j + 1)));
                }
                ev_all.add(row, seen[k][n], evals.f(row, "f"));
            }
        };
        if !res.s(i, "error").is_empty() {
            // R stopped with an error: so must lifex, after the same evaluations
            let e = out.expect_err("R stopped with an error");
            eprintln!("nlm {name:<10} error \"{e}\" (R \"{}\")", res.s(i, "error"));
            assert_eq!(e.to_string(), res.s(i, "error"));
            if APPLE {
                compare_evals(&seen, &mut ev_all);
            }
            continue;
        }
        let r = out.unwrap();
        let mut d = MaxDiff::default();
        d.add(0, r.minimum, res.f(i, "minimum"));
        for j in 0..n {
            d.add(
                1 + j,
                r.estimate[j],
                res.f(i, &format!("estimate{}", j + 1)),
            );
            d.add(
                10 + j,
                r.gradient[j],
                res.f(i, &format!("gradient{}", j + 1)),
            );
        }
        eprintln!(
            "nlm {name:<10} code {} (R {}), {} iterations (R {}), {} evaluations, {} replaced, largest relative difference {:.1e}",
            r.code,
            res.s(i, "code"),
            r.iterations,
            res.s(i, "iterations"),
            r.evaluations,
            r.replaced,
            d.max
        );
        if APPLE {
            assert_eq!(r.code.to_string(), res.s(i, "code"), "{name}: code");
            assert_eq!(
                r.iterations.to_string(),
                res.s(i, "iterations"),
                "{name}: iterations"
            );
            compare_evals(&seen, &mut ev_all);
        }
        for (k, v) in [r.minimum].iter().chain(&r.estimate).enumerate() {
            let rv = if k == 0 {
                res.f(i, "minimum")
            } else {
                res.f(i, &format!("estimate{k}"))
            };
            all.add(i, *v, rv);
        }
        if !APPLE {
            // minima near zero: compare absolutely
            assert!((r.minimum - res.f(i, "minimum")).abs() < 1e-8, "{name}");
            for j in 0..n {
                let rv = res.f(i, &format!("estimate{}", j + 1));
                assert!((r.estimate[j] - rv).abs() < 1e-5, "{name}: estimate {j}");
            }
        }
    }
    if APPLE {
        all.check("nlm results", 0.0);
        ev_all.check("nlm evaluations (points and values)", 0.0);
    }
}

/// The equation-1 rows of the first ten wpp2019 countries: X (with intercept) and y.
fn small_problem() -> (Vec<Vec<f64>>, Vec<f64>) {
    let d = load("tlm_small_data.csv");
    let mut x = Vec::new();
    let mut y = Vec::new();
    for i in 0..d.len() {
        y.push(d.f(i, "G"));
        x.push(vec![
            1.0,
            d.f(i, "e0.1953"),
            d.f(i, "Gprev"),
            d.f(i, "e0"),
            d.f(i, "e0d75"),
        ]);
    }
    (x, y)
}

#[test]
fn lm_fit_and_lm_wfit_match_r() {
    let (x, y) = small_problem();
    let n = y.len();
    let p = 5;
    let mut xc = vec![0.0; n * p];
    for i in 0..n {
        for j in 0..p {
            xc[i + j * n] = x[i][j];
        }
    }
    let w: Vec<f64> = (1..=n).map(|i| 1.0 + (i % 7) as f64 / 10.0).collect();
    let lf = lm_fit(&xc, n, p, &y).unwrap();
    let lw = lm_wfit(&xc, n, p, &y, &w).unwrap();
    let t = load("tlm_small_lm.csv");
    let mut d = MaxDiff::default();
    for i in 0..n {
        d.add(i, lf.residuals[i], t.f(i, "fit_resid"));
        d.add(i, lf.fitted[i], t.f(i, "fit_fitted"));
        d.add(i, lw.residuals[i], t.f(i, "wfit_resid"));
        d.add(i, lw.fitted[i], t.f(i, "wfit_fitted"));
    }
    for j in 0..p {
        d.add(j, lf.coefficients[j], t.f(j, "fit_coef"));
        d.add(j, lw.coefficients[j], t.f(j, "wfit_coef"));
    }
    d.check("lm.fit and lm.wfit", tol(1e-12));
}

#[test]
fn tlm_matches_hett_iteration_by_iteration() {
    let (x, y) = small_problem();
    let mut trace = TlmTrace::default();
    let fit = tlm_traced(&x, &y, 5, 2.0, Some(&mut trace)).unwrap();
    let tr = load("tlm_small_trace.csv");
    assert_eq!(trace.iterations.len(), tr.len(), "iterations");
    let mut d = MaxDiff::default();
    for (i, it) in trace.iterations.iter().enumerate() {
        d.add(i, it.dof, tr.f(i, "dof"));
        d.add(i, it.loglik, tr.f(i, "logLik"));
        for j in 0..5 {
            d.add(i, it.beta[j], tr.f(i, &format!("b{}", j + 1)));
        }
        d.add(i, it.lambda, tr.f(i, "lambda"));
        d.add(i, it.sum_sq, tr.f(i, "sum_sq"));
        d.add(i, it.sum_sigma, tr.f(i, "sum_sigma"));
        if let Some(o) = &it.nlm {
            d.add(i, o.minimum, tr.f(i, "nlm_minimum"));
            if APPLE {
                // a gradient near zero: compared only where it must be identical
                d.add(i, o.gradient[0], tr.f(i, "nlm_gradient"));
                assert_eq!(o.code.to_string(), tr.s(i, "nlm_code"), "iteration {i}");
                assert_eq!(o.iterations.to_string(), tr.s(i, "nlm_iterations"));
            }
        }
    }
    eprintln!(
        "tlm (small): {} iterations, dof {:.15}, {} evaluations of dof.profile",
        fit.iter,
        fit.dof,
        trace.evals.len()
    );
    // elsewhere the last bit of log and exp moves nlm's path a little (dof within about 1e-7)
    d.check("tlm iterations (small problem)", tol(1e-5));
    if APPLE {
        let ev = load("tlm_small_nlm_evals.csv");
        assert_eq!(trace.evals.len(), ev.len(), "evaluations of dof.profile");
        let mut e = MaxDiff::default();
        for (k, (it, dof, f)) in trace.evals.iter().enumerate() {
            assert_eq!(it.to_string(), ev.s(k, "iter"));
            e.add(k, *dof, ev.f(k, "dof"));
            e.add(k, *f, ev.f(k, "f"));
        }
        e.check("dof.profile evaluations", 0.0);
        let v = load("tlm_small_vectors.csv");
        let first = trace.first.as_ref().unwrap();
        let mut m = MaxDiff::default();
        for (c, name) in ["sqResid", "sigmaI", "orthoI", "randCoef"]
            .iter()
            .enumerate()
        {
            for i in 0..v.len() {
                m.add(i, first[c][i], num(v.s(i, name)));
            }
        }
        m.check("first iteration's vectors", 0.0);
    }
}
