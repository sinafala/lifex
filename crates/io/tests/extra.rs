//! `run.e0.mcmc.extra` against R: with R's generators (`set.seed(31)`), the added population's
//! starting values in both chains and then its draws in each chain, sampled given R's world
//! draws (picked from chain 1's, bayesLife issue #12), draw by draw.

#![cfg(all(target_os = "macos", target_arch = "aarch64"))]

use lifex_core::data::prepare_with_extra;
use lifex_core::extra::{extra_indices, initial_extra, sample_extra_chain};
use lifex_core::mcmc::{COUNTRY_NAMES, Kernel, Model, WORLD_NAMES, World};
use lifex_core::options::Options;
use lifex_core::projection::thinned_burnin;
use lifex_core::rrng::RRng;
use lifex_core::samplers::Events;
use lifex_io::{parse_r_number, read_e0_table};
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

#[test]
fn extra_population_replays_run_e0_mcmc_extra() {
    let opts = Options::annual();
    let table = read_e0_table(&fixture("synth_e0.csv")).unwrap();
    let main = lifex_core::data::prepare(&table, 1905, 1958, &opts).unwrap();
    let p = prepare_with_extra(&table, 1905, 1958, &opts, &[90005]).unwrap();
    let model = Model::new(&p, &opts);
    // the prediction-only populations are processed again, then 90005 (bayesTFR's rule)
    let (replace, new) = extra_indices(main.n_estimation, main.n_countries(), p.n_countries());
    let countries: Vec<usize> = replace.iter().chain(&new).copied().collect();
    let xi = countries.iter().position(|&c| p.codes[c] == 90005).unwrap();
    // R's world draws and the added population's draws, both chains
    let mut world = vec![vec![[0.0f64; 13]; 60]; 2];
    let mut extra = vec![vec![[0.0f64; 6]; 60]; 2];
    let mut rdr = csv::Reader::from_path(fixture("extra_synth.csv")).unwrap();
    for rec in rdr.records() {
        let r = rec.unwrap();
        let ch = parse_r_number(&r[0]).unwrap() as usize - 1;
        let d = parse_r_number(&r[1]).unwrap() as usize - 1;
        let v = parse_r_number(&r[4]).unwrap();
        if parse_r_number(&r[2]).unwrap().is_nan() {
            world[ch][d][WORLD_NAMES.iter().position(|w| *w == &r[3]).unwrap()] = v;
        } else {
            extra[ch][d][COUNTRY_NAMES.iter().position(|w| *w == &r[3]).unwrap()] = v;
        }
    }
    let tb = thinned_burnin(1, 10);
    let pool: Vec<World> = world
        .iter()
        .flat_map(|c| c[tb..].iter().map(World::from_array))
        .collect();
    let pick_from = 60 - tb; // chain 1's draws after burn-in (bayesLife issue #12)
    let mut rng = RRng::set_seed(31);
    let inits: Vec<_> = (0..2)
        .map(|_| initial_extra(&model, &replace, &new, &mut rng))
        .collect();
    let mut ev = Events::default();
    let (mut n, mut worst) = (0, 0.0f64);
    for ch in 0..2 {
        let out = sample_extra_chain(
            &model,
            &countries,
            &pool,
            pick_from,
            60,
            &inits[ch],
            Kernel::Exact,
            &mut rng,
            &mut ev,
        )
        .unwrap();
        for d in 0..60 {
            for j in 0..6 {
                let (a, b) = (out[d][xi][j], extra[ch][d][j]);
                let rel = ((a - b) / b).abs();
                assert!(
                    rel < 1e-13,
                    "chain {}, draw {}, {}: lifex {a}, R {b}",
                    ch + 1,
                    d + 1,
                    COUNTRY_NAMES[j]
                );
                worst = worst.max(rel);
                n += 1;
            }
        }
    }
    eprintln!(
        "run.e0.mcmc.extra replay: {n} values of the added population agree with R within {worst:.1e}"
    );
}
