//! The pieces of lifex-core that lifexR uses to run bayesLife's loops from R: R's `.Random.seed`
//! in and out, a chain run in chunks that store bayesLife's draws, a chain resumed with its
//! streams where they stood, and the added populations' updates from given world parameters.

mod common;
use common::load;
use lifex_core::dl::CountryData;
use lifex_core::extra::{sample_extra_chain, update_extra};
use lifex_core::mcmc::{
    ChainRunner, Kernel, Model, PositionsError, StreamPositions, SweepConfig, World, initial_state,
    run_chain,
};
use lifex_core::options::Options;
use lifex_core::rrng::{RRng, RSeedError};
use lifex_core::samplers::{Events, runif};

fn seeds(case: &str) -> Vec<f64> {
    let t = load("r_random_seed.csv");
    (0..t.len())
        .filter(|&i| t.s(i, "case") == case)
        .map(|i| t.f(i, "value"))
        .collect()
}

#[test]
fn random_seed_in_and_out_as_r_keeps_it() {
    let s1: Vec<i32> = seeds("after_set_seed").iter().map(|&v| v as i32).collect();
    let s2: Vec<i32> = seeds("after_draws").iter().map(|&v| v as i32).collect();
    let next = seeds("next_uniform");
    // set.seed(42)'s state is what lifex's set_seed makes
    assert_eq!(RRng::set_seed(42).to_r_seed(), s1);
    // the same draws from R's state lead to R's later state
    let mut g = RRng::from_r_seed(&s1).unwrap();
    for _ in 0..1000 {
        runif(&mut g, 0.0, 1.0);
    }
    for _ in 0..7 {
        g.norm_rand();
    }
    assert_eq!(g.to_r_seed(), s2);
    // and from R's later state, R's next draws
    let mut h = RRng::from_r_seed(&s2).unwrap();
    for (i, &u) in next.iter().enumerate() {
        assert_eq!(h.unif_rand(), u, "uniform {i}");
    }
    // states that are not R's default Mersenne-Twister are refused
    assert!(matches!(
        RRng::from_r_seed(&s1[..10]),
        Err(RSeedError::Length(10))
    ));
    let mut other = s1.clone();
    other[0] = 10407;
    assert!(matches!(
        RRng::from_r_seed(&other),
        Err(RSeedError::Kinds(10407))
    ));
}

/// A small synthetic model: a few countries with gains that follow a double-logistic.
fn model() -> Model {
    let opts = Options::annual();
    let data: Vec<CountryData> = (0..6)
        .map(|c| {
            let mut d = CountryData::default();
            let mut e = 40.0 + 5.0 * c as f64;
            for t in 0..30 {
                let gain = 0.25 + 0.01 * ((t * 7 + c * 3) % 11) as f64;
                d.years.push(1950 + t);
                d.e0.push(e);
                d.dct.push(gain);
                d.loess.push(1.0);
                e += gain;
            }
            d
        })
        .collect();
    Model::from_data(data, &opts)
}

#[test]
fn chunks_store_bayeslifes_draws() {
    let m = model();
    let cfg = SweepConfig::default();
    let (niter, thin, seed) = (57, 5, 11);
    let init = initial_state(&m, seed, 0, 1);
    let whole = run_chain(&m, init.clone(), niter, thin, seed, 0, cfg).unwrap();
    // the same chain in uneven chunks, the starting state stored by the caller
    let mut r = ChainRunner::resume(&m, init, 1, thin, seed, 0, cfg);
    let mut iters = vec![1];
    let mut world = vec![whole.draws.world[0]];
    for end in [3, 10, 11, 30, 44, 57] {
        r.advance_to(&m, end, niter).unwrap();
        let d = r.take_draws();
        iters.extend(&d.iters);
        world.extend(&d.world);
        assert!(r.draws.is_empty());
    }
    assert_eq!(iters, whole.draws.iters);
    assert_eq!(iters.last(), Some(&niter));
    assert_eq!(world, whole.draws.world);
    assert_eq!(r.state, whole.last);
    assert_eq!(r.iter, niter);
}

#[test]
fn a_chain_resumed_at_its_stream_positions_is_one_run_without_a_stop() {
    let m = model();
    let (niter, thin, seed, chain) = (60, 3, 17, 1);
    for threads in [false, true] {
        let cfg = SweepConfig {
            kernel: Kernel::Fast,
            parallel: threads,
        };
        let init = initial_state(&m, seed, chain, 2);
        let whole = run_chain(&m, init.clone(), niter, thin, seed, chain, cfg).unwrap();
        // a first call to iteration 30, as lifexR's run.e0.mcmc(iter = 30) makes it
        let mut first = ChainRunner::resume(&m, init, 1, thin, seed, chain, cfg);
        first.advance_to(&m, 30, 30).unwrap();
        let mut world = vec![whole.draws.world[0]];
        world.extend(first.take_draws().world);
        let (state, positions) = (first.state.clone(), first.positions());
        // the positions through their decimal form, as lifexR keeps them in its file
        let (w, c) = positions.to_decimal();
        let positions = StreamPositions::from_decimal(&w, &c).unwrap();
        // the continuation from bayesLife's stored state, with the streams where they stood
        let mut next =
            ChainRunner::resume_at(&m, state.clone(), 30, thin, seed, chain, cfg, &positions)
                .unwrap();
        next.advance_to(&m, niter, niter).unwrap();
        let rest = next.take_draws();
        world.extend(&rest.world);
        assert_eq!(world, whole.draws.world);
        assert_eq!(next.state, whole.last);
        // with new streams (lifexR's fallback) the continuation is another chain
        let mut fresh = ChainRunner::resume(&m, state, 30, thin, seed, chain, cfg);
        fresh.advance_to(&m, niter, niter).unwrap();
        assert_ne!(fresh.take_draws().world, rest.world);
    }
    // positions for another number of countries are refused
    let init = initial_state(&m, seed, chain, 2);
    let short = StreamPositions {
        world: 0,
        countries: vec![0; 5],
    };
    let cfg = SweepConfig::default();
    assert!(matches!(
        ChainRunner::resume_at(&m, init, 1, thin, seed, chain, cfg, &short),
        Err(PositionsError::Countries {
            positions: 5,
            streams: 6
        })
    ));
}

#[test]
fn extra_updates_from_given_worlds_are_sample_extra_chain() {
    let m = model();
    let pool: Vec<World> = (0..9)
        .map(|s| initial_state(&m, 100 + s, 0, 3).world)
        .collect();
    let init: Vec<_> = initial_state(&m, 5, 0, 1).countries[4..].to_vec();
    let extra = [4, 5];
    let mut a = RRng::set_seed(3);
    let mut ev = Events::default();
    let from_pool = sample_extra_chain(
        &m,
        &extra,
        &pool,
        9,
        20,
        &init,
        Kernel::Exact,
        &mut a,
        &mut ev,
    )
    .unwrap();
    let mut b = RRng::set_seed(3);
    let picks: Vec<World> = (0..20)
        .map(|_| pool[lifex_core::samplers::RandomSource::unif_index(&mut b, 9)])
        .collect();
    let given = update_extra(&m, &extra, &picks, &init, Kernel::Exact, &mut b, &mut ev).unwrap();
    assert_eq!(from_pool, given);
    assert_eq!(a.to_r_seed(), b.to_r_seed());
}
