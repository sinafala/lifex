//! Exact tests of the deterministic pieces against R (scoping plan, section 6.1): R's nmath
//! functions, bayesLife's truncated normal, the spread look-up, the double-logistic, a country's
//! log-density (exact and fast kernels), the world-level log-densities and the options.

mod common;
use common::{MaxDiff, load, num};
use lifex_core::dl::{
    CountryData, FastKernel, FastWork, dnorm_trunc, g_dl, logdens_country_exact, logdens_lambda,
    logdens_world_mean, par_integral,
};
use lifex_core::nmath::{dgamma, dnorm, pnorm};
use lifex_core::options::Options;
use lifex_core::spread;
use std::collections::HashMap;

#[test]
fn nmath_pnorm_matches_r() {
    let t = load("nmath_pnorm.csv");
    let mut m = MaxDiff::default();
    for i in 0..t.len() {
        let v = pnorm(t.f(i, "x"), t.f(i, "mu"), t.f(i, "sigma"));
        m.add(i, v, t.f(i, "value"));
    }
    m.check("pnorm", 1e-15);
}

#[test]
fn nmath_dnorm_matches_r() {
    let t = load("nmath_dnorm.csv");
    let mut m = MaxDiff::default();
    for i in 0..t.len() {
        let v = dnorm(t.f(i, "x"), t.f(i, "mu"), t.f(i, "sigma"));
        m.add(i, v, t.f(i, "value"));
    }
    m.check("dnorm", 1e-14);
}

#[test]
fn nmath_dgamma_matches_r() {
    let t = load("nmath_dgamma.csv");
    let mut m = MaxDiff::default();
    for i in 0..t.len() {
        let v = dgamma(t.f(i, "x"), t.f(i, "shape"), t.f(i, "rate"));
        m.add(i, v, t.f(i, "value"));
    }
    m.check("dgamma", 1e-12);
}

#[test]
fn truncated_normal_and_par_integral_match_r() {
    let t = load("dnorm_trunc.csv");
    let mut m = MaxDiff::default();
    for i in 0..t.len() {
        let v = dnorm_trunc(
            t.f(i, "x"),
            t.f(i, "mean"),
            t.f(i, "sd"),
            t.f(i, "low"),
            t.f(i, "high"),
        );
        m.add(i, v, t.f(i, "value"));
    }
    m.check("dnorm.trunc", 1e-14);
    let t = load("par_integral.csv");
    let mut m = MaxDiff::default();
    for i in 0..t.len() {
        let v = par_integral(
            t.f(i, "par"),
            t.f(i, "sigma_inv"),
            t.f(i, "low"),
            t.f(i, "up"),
        );
        m.add(i, v, t.f(i, "value"));
    }
    m.check("par.integral", 1e-14);
}

#[test]
fn spread_lookup_matches_cut() {
    let t = load("spread_lookup.csv");
    let tab = spread::table();
    let (mut same_index, mut same_value) = (0, 0);
    for i in 0..t.len() {
        let v = t.f(i, "value");
        let r_index = t.f(i, "index");
        let ours = spread::interval(&tab.x, v);
        match ours {
            Some(k) => assert_eq!(k as f64, r_index, "row {i}: value {v}"),
            None => assert!(r_index.is_nan(), "row {i}: value {v}: R gives {r_index}"),
        }
        same_index += 1;
        let r_spread = t.f(i, "spread");
        match spread::lookup(v) {
            Some(s) => assert_eq!(s.to_bits(), r_spread.to_bits(), "row {i}"),
            None => assert!(r_spread.is_nan(), "row {i}"),
        }
        same_value += 1;
    }
    eprintln!("spread look-up: {same_index} indices and {same_value} values identical to R");
}

fn pars_of(t: &common::Table, i: usize) -> [f64; 6] {
    [
        t.f(i, "d1"),
        t.f(i, "d2"),
        t.f(i, "d3"),
        t.f(i, "d4"),
        t.f(i, "k"),
        t.f(i, "z"),
    ]
}

#[test]
fn double_logistic_matches_r() {
    let t = load("g_dl6.csv");
    let mut m = MaxDiff::default();
    for i in 0..t.len() {
        let v = g_dl(&pars_of(&t, i), t.f(i, "l"), t.f(i, "p1"), t.f(i, "p2"));
        m.add(i, v, t.f(i, "value"));
    }
    m.check("g.dl6", 1e-12);
}

/// The data sets of the log-density fixtures: two synthetic, four wpp2019 countries.
fn country_datasets() -> HashMap<String, CountryData> {
    let mut sets: HashMap<String, CountryData> = HashMap::new();
    let s = load("synthetic_dldata.csv");
    for i in 0..s.len() {
        let d = sets.entry(s.s(i, "data").to_string()).or_default();
        d.e0.push(s.f(i, "e0"));
        d.dct.push(s.f(i, "dct"));
        d.loess.push(s.f(i, "loess"));
        d.years.push(0);
    }
    let w = load("wpp2019_dldata.csv");
    for i in 0..w.len() {
        let d = sets.entry(w.s(i, "country_code").to_string()).or_default();
        d.e0.push(w.f(i, "e0"));
        d.dct.push(w.f(i, "dct"));
        d.loess.push(w.f(i, "loess"));
        d.years.push(w.f(i, "year") as i32);
    }
    sets
}

#[test]
fn country_log_density_matches_r() {
    let t = load("logdens_country.csv");
    let sets = country_datasets();
    let mut exact = MaxDiff::default();
    let mut fast = MaxDiff::default();
    let mut n_inf = 0;
    for i in 0..t.len() {
        let data = &sets[t.s(i, "data")];
        let idx = t.f(i, "par_idx") as usize - 1;
        let (x, mean, sd, low, up) = (
            t.f(i, "x"),
            t.f(i, "mean"),
            t.f(i, "sd"),
            t.f(i, "low"),
            t.f(i, "up"),
        );
        let (p1, p2, omega) = (t.f(i, "p1"), t.f(i, "p2"), t.f(i, "omega"));
        let pars = pars_of(&t, i);
        let r = t.f(i, "value");
        let v = logdens_country_exact(x, mean, sd, low, up, idx, &pars, p1, p2, omega, data);
        exact.add(i, v, r);
        if r == f64::NEG_INFINITY {
            n_inf += 1;
        }
        // the fast kernel, as the sampler calls it
        let mut work = FastWork::default();
        work.set_omega(data, omega);
        let fk = FastKernel::new(data, &mut work, &pars, idx, p1, p2);
        let zc = pnorm(up, mean, sd) - pnorm(low, mean, sd);
        let prior = if x < low || x > up {
            0.0
        } else {
            dnorm(x, mean, sd) / zc
        };
        fast.add(i, fk.loglik(x) + prior.ln(), r);
    }
    eprintln!(
        "country log-density: {n_inf} of {} cases are -Inf in R",
        t.len()
    );
    exact.check("country log-density, exact kernel", 1e-12);
    fast.check("country log-density, fast kernel", 1e-10);
}

#[test]
fn world_log_densities_match_r() {
    let t = load("logdens_world.csv");
    let mut mean_d = MaxDiff::default();
    let mut lam_d = MaxDiff::default();
    for i in 0..t.len() {
        let par_c: Vec<f64> = t.s(i, "par_c").split(';').map(num).collect();
        let r = t.f(i, "value");
        match t.s(i, "fn") {
            "Triangle.k.z" => {
                let v = logdens_world_mean(
                    t.f(i, "par"),
                    t.f(i, "low"),
                    t.f(i, "up"),
                    t.f(i, "alpha"),
                    t.f(i, "delta"),
                    &par_c,
                    t.f(i, "sd"),
                    t.f(i, "c_low"),
                    t.f(i, "c_up"),
                );
                mean_d.add(i, v, r);
            }
            "lambda" => {
                let v = logdens_lambda(
                    t.f(i, "par"),
                    t.f(i, "nu"),
                    t.f(i, "c_low"),
                    t.f(i, "c_up"),
                    t.f(i, "world"),
                    &par_c,
                    t.f(i, "tau_sq"),
                );
                lam_d.add(i, v, r);
            }
            other => panic!("unknown function {other}"),
        }
    }
    mean_d.check("logdensity.Triangle.k.z", 1e-12);
    lam_d.check("logdensity.lambda", 1e-12);
}

#[test]
fn options_match_e0mcmc1y_options() {
    let t = load("options_annual.csv");
    let o = Options::annual();
    let mut expect: HashMap<String, f64> = HashMap::new();
    for i in 0..t.len() {
        expect.insert(t.s(i, "name").to_string(), t.f(i, "value"));
    }
    let mut ours: Vec<(String, f64)> = Vec::new();
    let mut add = |name: String, v: f64| ours.push((name, v));
    for i in 0..6 {
        add(format!("a{}", i + 1), o.a[i]);
        add(format!("delta{}", i + 1), o.delta[i]);
        add(format!("tau{}", i + 1), o.tau[i]);
    }
    for i in 0..4 {
        let j = i + 1;
        add(format!("Triangle.ini.low{j}"), o.triangle.ini_low[i]);
        add(format!("Triangle.ini.up{j}"), o.triangle.ini_up[i]);
        add(format!("Triangle.prior.low{j}"), o.triangle.prior_low[i]);
        add(format!("Triangle.prior.up{j}"), o.triangle.prior_up[i]);
        add(
            format!("Triangle.slice.width{j}"),
            o.triangle.slice_width[i],
        );
        add(format!("lambda.ini.low{j}"), o.lambda.ini_low[i]);
        add(format!("lambda.ini.up{j}"), o.lambda.ini_up[i]);
        add(format!("lambda.slice.width{j}"), o.lambda.slice_width[i]);
        add(
            format!("Triangle.c.ini.norm.mean{j}"),
            o.triangle_c.ini_mean[i],
        );
        add(format!("Triangle.c.ini.norm.sd{j}"), o.triangle_c.ini_sd[i]);
        add(
            format!("Triangle.c.prior.low{j}"),
            o.triangle_c.prior_low[i],
        );
        add(format!("Triangle.c.prior.up{j}"), o.triangle_c.prior_up[i]);
        add(
            format!("Triangle.c.slice.width{j}"),
            o.triangle_c.slice_width[i],
        );
    }
    add("k.ini.low".into(), o.k.ini_low);
    add("k.ini.up".into(), o.k.ini_up);
    add("k.prior.low".into(), o.k.prior_low);
    add("k.prior.up".into(), o.k.prior_up);
    add("z.ini.low".into(), o.z.ini_low);
    add("z.ini.up".into(), o.z.ini_up);
    add("z.prior.low".into(), o.z.prior_low);
    add("z.prior.up".into(), o.z.prior_up);
    add("z.slice.width".into(), o.z.slice_width);
    add("lambda.k.ini.low".into(), o.lambda_k.ini_low);
    add("lambda.k.ini.up".into(), o.lambda_k.ini_up);
    add("lambda.z.ini.low".into(), o.lambda_z.ini_low);
    add("lambda.z.ini.up".into(), o.lambda_z.ini_up);
    add("lambda.z.slice.width".into(), o.lambda_z.slice_width);
    add("omega.ini.low".into(), o.omega.ini_low);
    add("omega.ini.up".into(), o.omega.ini_up);
    add("omega.slice.width".into(), o.omega.slice_width);
    add("k.c.ini.norm.mean".into(), o.k_c.ini_mean[0]);
    add("k.c.ini.norm.sd".into(), o.k_c.ini_sd[0]);
    add("k.c.prior.low".into(), o.k_c.prior_low[0]);
    add("k.c.prior.up".into(), o.k_c.prior_up[0]);
    add("k.c.slice.width".into(), o.k_c.slice_width[0]);
    add("z.c.ini.norm.mean".into(), o.z_c.ini_mean[0]);
    add("z.c.ini.norm.sd".into(), o.z_c.ini_sd[0]);
    add("z.c.prior.low".into(), o.z_c.prior_low[0]);
    add("z.c.prior.up".into(), o.z_c.prior_up[0]);
    add("z.c.slice.width".into(), o.z_c.slice_width[0]);
    add("nu".into(), o.nu);
    add("dl.p1".into(), o.dl_p1);
    add("dl.p2".into(), o.dl_p2);
    add("sumTriangle.lim1".into(), o.sum_triangle_lim[0]);
    add("sumTriangle.lim2".into(), o.sum_triangle_lim[1]);
    add("outliers1".into(), o.outliers[0]);
    add("outliers2".into(), o.outliers[1]);
    for (name, v) in &ours {
        let r = expect
            .get(name)
            .unwrap_or_else(|| panic!("R has no option {name}"));
        assert_eq!(v.to_bits(), r.to_bits(), "{name}: lifex {v}, R {r}");
    }
    eprintln!(
        "options: {} values identical to R ({} in R's list)",
        ours.len(),
        expect.len()
    );
}
