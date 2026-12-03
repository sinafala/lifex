//! Chains on bayesLife's wpp2019 data: the draws do not depend on the threads, repeat with the
//! seed, and stay inside the parameters' bounds.

use lifex_core::data::prepare;
use lifex_core::mcmc::{Kernel, Model, SweepConfig, initial_state, run_chain};
use lifex_core::options::Options;
use lifex_io::read_e0_table;
use std::path::PathBuf;

fn model() -> Model {
    let path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/wpp2019_e0F_annual.csv");
    let table = read_e0_table(&path).unwrap();
    let opts = Options::annual();
    let p = prepare(&table, 1950, 2020, &opts).unwrap();
    Model::new(&p, &opts)
}

#[test]
fn draws_do_not_depend_on_threads_and_repeat_with_the_seed() {
    let m = model();
    let init = initial_state(&m, 42, 0, 3);
    let seq = SweepConfig {
        kernel: Kernel::Fast,
        parallel: false,
    };
    let par = SweepConfig {
        kernel: Kernel::Fast,
        parallel: true,
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let a = run_chain(&m, init.clone(), 60, 5, 42, 0, seq).unwrap();
    let b = pool.install(|| run_chain(&m, init.clone(), 60, 5, 42, 0, par).unwrap());
    let c = run_chain(&m, init.clone(), 60, 5, 42, 0, seq).unwrap();
    assert_eq!(
        a.draws.world, b.draws.world,
        "threads changed the world draws"
    );
    assert_eq!(
        a.draws.countries, b.draws.countries,
        "threads changed the country draws"
    );
    assert_eq!(
        a.draws.world, c.draws.world,
        "the same seed gave other draws"
    );
    assert_eq!(
        a.draws.iters,
        (0..=12)
            .map(|i| if i == 0 { 1 } else { 5 * i })
            .collect::<Vec<u64>>()
    );
    let other = run_chain(&m, init, 60, 5, 42, 1, seq).unwrap();
    assert_ne!(
        a.draws.world, other.draws.world,
        "another chain gave the same draws"
    );
}

#[test]
fn draws_stay_within_bounds() {
    let m = model();
    let o = &m.opts;
    let out = run_chain(
        &m,
        initial_state(&m, 7, 0, 1),
        200,
        1,
        7,
        0,
        SweepConfig::default(),
    )
    .unwrap();
    for (d, w) in out.draws.world.iter().enumerate() {
        let s: f64 = w[..4].iter().sum();
        assert!(
            s >= o.sum_triangle_lim[0] - 1e-9 && s <= o.sum_triangle_lim[1] + 1e-9,
            "draw {d}: sum {s}"
        );
        assert!(w[4] >= o.k.prior_low && w[4] <= o.k.prior_up);
        assert!(w[5] >= o.z.prior_low && w[5] <= o.z.prior_up);
        assert!(w[6..12].iter().all(|&l| l > 0.0));
        assert!(w[12] > 0.0 && w[12] <= 10.0);
    }
    for (i, p) in out.draws.countries.iter().enumerate() {
        let b = &m.bounds[i % m.n_countries()];
        for j in 0..6 {
            assert!(
                p[j] >= b.low[j] && p[j] <= b.up[j],
                "country {} parameter {j}: {}",
                i % m.n_countries(),
                p[j]
            );
        }
        let s: f64 = p[..4].iter().sum();
        assert!(s >= o.sum_triangle_lim[0] - 1e-9 && s <= o.sum_triangle_lim[1] + 1e-9);
    }
    assert_eq!(out.events.delta_sweeps_exhausted, 0);
}
