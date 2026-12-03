//! The replay mode against R (scoping plan, section 6.4): with R's generators, lifex reproduces
//! R bayesLife's sequential chain (`run.e0.mcmc(nr.chains = 1, parallel = FALSE, seed = 3)`) on
//! the synthetic file, draw by draw, for all 200 iterations.  R's reference was computed on
//! Apple Silicon, where its C code uses the same maths library and fused multiply-adds as lifex's
//! replay; elsewhere a last-bit difference may change a slice decision, so the test runs there.

#![cfg(all(target_os = "macos", target_arch = "aarch64"))]

use lifex_core::data::prepare;
use lifex_core::mcmc::{COUNTRY_NAMES, Kernel, Model, WORLD_NAMES, run_chain_replay};
use lifex_core::options::Options;
use lifex_io::{parse_r_number, read_e0_table};
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

#[test]
fn replay_reproduces_rs_sequential_chain() {
    let table = read_e0_table(&fixture("synth_e0.csv")).unwrap();
    let opts = Options::annual();
    let p = prepare(&table, 1905, 1958, &opts).unwrap();
    let model = Model::new(&p, &opts);
    for kernel in [Kernel::Exact, Kernel::Fast] {
        let out = run_chain_replay(&model, 3, 200, 1, kernel, None).unwrap();
        let mut rdr = csv::Reader::from_path(fixture("replay_synth.csv")).unwrap();
        let (mut n, mut worst) = (0usize, 0.0f64);
        let mut first_bad: Option<String> = None;
        for rec in rdr.records() {
            let r = rec.unwrap();
            let draw = parse_r_number(&r[0]).unwrap() as usize - 1;
            let code = parse_r_number(&r[1]).unwrap();
            let name = &r[2];
            let value = parse_r_number(&r[3]).unwrap();
            let ours = if code.is_nan() {
                let j = WORLD_NAMES.iter().position(|w| *w == name).unwrap();
                out.draws.world[draw][j]
            } else {
                let c = p.codes.iter().position(|&x| x == code as i64).unwrap();
                let j = COUNTRY_NAMES.iter().position(|w| *w == name).unwrap();
                out.draws.countries[draw * p.n_countries() + c][j]
            };
            let d = if value == 0.0 {
                ours.abs()
            } else {
                ((ours - value) / value).abs()
            };
            if d > 1e-13 && first_bad.is_none() {
                first_bad = Some(format!(
                    "draw {}: {name} {code}: lifex {ours}, R {value}",
                    draw + 1
                ));
            }
            worst = worst.max(d);
            n += 1;
        }
        eprintln!(
            "replay, {kernel:?} kernel: {n} values, largest relative difference from R {worst:.2e}"
        );
        if kernel == Kernel::Exact {
            assert!(
                first_bad.is_none(),
                "the replay leaves R's chain at {}",
                first_bad.unwrap()
            );
        }
    }
}
