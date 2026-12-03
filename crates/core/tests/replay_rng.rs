//! R's generators against R (the replay mode, scoping plan section 6.4): the same seed must give
//! the same uniform, normal, exponential and gamma draws, bit for bit.

mod common;
use common::{MaxDiff, load};
use lifex_core::rrng::{RRng, qnorm_std};
use lifex_core::samplers::{rexp, rgamma, rnorm, runif};

fn case(t: &common::Table, name: &str) -> Vec<f64> {
    (0..t.len())
        .filter(|&i| t.s(i, "case") == name)
        .map(|i| t.f(i, "value"))
        .collect()
}

/// R's reference draws come from Apple Silicon, where the replay is meant to run and must match
/// bit for bit; elsewhere the system's `exp` and `log` (in the gamma draws) may differ from
/// macOS's in the last bit.
const ELSEWHERE: f64 = if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
    0.0
} else {
    1e-14
};

fn check(name: &str, ours: &[f64], r: &[f64], tol: f64) {
    let tol = tol.max(ELSEWHERE);
    assert_eq!(ours.len(), r.len(), "{name}: lengths");
    let mut m = MaxDiff::default();
    for (i, (a, b)) in ours.iter().zip(r).enumerate() {
        m.add(i, *a, *b);
    }
    m.check(name, tol);
}

#[test]
fn r_generators_match_r() {
    let t = load("r_rng.csv");
    let mut g = RRng::set_seed(1);
    let v: Vec<f64> = (0..2000).map(|_| runif(&mut g, 0.0, 1.0)).collect();
    check("runif", &v, &case(&t, "runif"), 0.0);
    let mut g = RRng::set_seed(-5);
    let v: Vec<f64> = (0..700).map(|_| runif(&mut g, 0.0, 1.0)).collect();
    check(
        "runif, negative seed",
        &v,
        &case(&t, "runif_negative_seed"),
        0.0,
    );
    let mut g = RRng::set_seed(2);
    let v: Vec<f64> = (0..2000).map(|_| rnorm(&mut g, 0.0, 1.0)).collect();
    check("rnorm (inversion)", &v, &case(&t, "rnorm"), 0.0);
    let mut g = RRng::set_seed(3);
    let v: Vec<f64> = (0..2000).map(|_| rexp(&mut g)).collect();
    check("rexp", &v, &case(&t, "rexp"), 0.0);
    let mut g = RRng::set_seed(4);
    let mut gam = |shape: f64, rate: f64| -> Vec<f64> {
        (0..500)
            .map(|_| rgamma(&mut g, shape, rate).unwrap())
            .collect()
    };
    check(
        "rgamma, shape 0.5",
        &gam(0.5, 1.0),
        &case(&t, "rgamma_0.5"),
        0.0,
    );
    check(
        "rgamma, shape 2",
        &gam(2.0, 3.0),
        &case(&t, "rgamma_2_rate3"),
        0.0,
    );
    check(
        "rgamma, shape 20",
        &gam(20.0, 0.7),
        &case(&t, "rgamma_20"),
        0.0,
    );
    check(
        "rgamma, shape 3000",
        &gam(3000.0, 1.0),
        &case(&t, "rgamma_3000"),
        0.0,
    );
    let mut g = RRng::set_seed(6);
    let mut v = Vec::new();
    for _ in 0..500 {
        v.push(rexp(&mut g));
        v.push(runif(&mut g, 0.0, 10.0));
        v.push(rnorm(&mut g, 2.0, 3.0));
        v.push(rgamma(&mut g, 5.0, 2.0).unwrap());
        v.push(runif(&mut g, 4.0, 4.0)); // no draw
        v.push(rnorm(&mut g, 1.0, 0.0)); // no draw
    }
    check("a mixed sequence", &v, &case(&t, "mixed"), 0.0);
    let q: Vec<f64> = case(&t, "qnorm_p").into_iter().map(qnorm_std).collect();
    check("qnorm", &q, &case(&t, "qnorm"), 0.0);
}
