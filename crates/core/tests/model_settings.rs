//! The model and the trajectories under a run's own settings, on synthetic data: starting values
//! given in the options, a model built from parts (as lifexR will build it from bayesLife's meta),
//! constant variance in the trajectories, and one country's trajectories from given draws.
//! Their agreement with R is tested in lifex-io's `settings` tests.

use lifex_core::dl::{CountryData, DlPars};
use lifex_core::mcmc::{Model, ModelError, initial_state, initial_state_for_chain};
use lifex_core::options::Options;
use lifex_core::projection::{
    BoundCounts, LowerBound, ProjectionError, TrajectorySettings, country_trajectories,
    generate_e0_trajectory, generate_trajectory,
};
use lifex_core::rng::{Slot, stream};

fn data(n: usize) -> Vec<CountryData> {
    (0..n)
        .map(|c| {
            let mut d = CountryData::default();
            for t in 0..5 {
                let e0 = 50.0 + c as f64 + t as f64;
                d.years.push(1950 + t);
                d.e0.push(e0);
                d.dct.push(0.3);
                d.loess.push(lifex_core::spread::lookup(e0).unwrap());
            }
            d
        })
        .collect()
}

const X: DlPars = [15.0, 40.0, 9.0, 20.0, 0.6, 0.12];

#[test]
fn a_model_from_parts_keeps_its_bounds_and_counts_every_gain() {
    let opts = Options::annual();
    let mut bounds = vec![opts.country_bounds(); 3];
    bounds[1].up[4] = 1.2;
    let mut d = data(3);
    // supplemental gains follow a country's others, as get.DLdata.for.estimation appends them
    d[2].years.push(1940);
    d[2].e0.push(45.0);
    d[2].dct.push(0.5);
    d[2].loess.push(lifex_core::spread::lookup(45.0).unwrap());
    let m = Model::from_parts(d, bounds.clone(), &opts).unwrap();
    assert_eq!(m.bounds, bounds);
    assert_eq!(m.psi_shape, (16.0 - 1.0) / 2.0);
    assert_eq!(
        Model::from_parts(data(2), vec![opts.country_bounds()], &opts).unwrap_err(),
        ModelError::Bounds {
            countries: 2,
            bounds: 1
        }
    );
    let mut bad = data(1);
    bad[0].loess.pop();
    assert_eq!(
        Model::from_parts(bad, vec![opts.country_bounds()], &opts).unwrap_err(),
        ModelError::Lengths(0)
    );
    assert_eq!(
        Model::from_parts(Vec::new(), Vec::new(), &opts).unwrap_err(),
        ModelError::NoCountries
    );
}

#[test]
fn starting_values_in_the_options_are_used_and_draw_nothing() {
    let mut opts = Options::annual();
    let model0 = Model::from_data(data(4), &opts);
    opts.set("k.ini", &[0.7, 0.8, 0.9]).unwrap();
    opts.set("omega.ini", &[2.0]).unwrap();
    // the four D's sum to 105, above the limit 86: bayesLife scales them, as for drawn ones
    for (i, v) in [20.0, 60.0, 5.0, 20.0].iter().enumerate() {
        opts.set(&format!("Triangle.ini.T{}", i + 1), &[*v])
            .unwrap();
    }
    let model = Model::from_data(data(4), &opts);
    for chain in 0..3 {
        let s = initial_state(&model, 5, chain, 3);
        assert_eq!(s.world.k, [0.7, 0.8, 0.9][chain]);
        assert_eq!(s.world.omega, 2.0);
        let sum: f64 = s.world.triangle.iter().sum();
        assert!((sum - opts.sum_triangle_lim[1]).abs() < 1e-12, "{sum}");
        assert!((s.world.triangle[1] / s.world.triangle[0] - 3.0).abs() < 1e-12);
    }
    // given values draw nothing: with every world value given, the countries' starting values
    // are those drawn first from the stream (as with one chain, where nothing is drawn either)
    let mut all = opts.clone();
    for name in Options::INI_NAMES {
        if all.get(name).unwrap().is_empty() {
            all.set(name, &[0.5]).unwrap();
        }
    }
    let given = Model::from_data(data(4), &all);
    let a = initial_state_for_chain(&given, &mut stream(5, 0, Slot::Init), 0, 3);
    let b = initial_state_for_chain(&model0, &mut stream(5, 0, Slot::Init), 0, 1);
    assert_eq!(a.countries, b.countries);
}

#[test]
fn constant_variance_trajectories_read_no_spread() {
    let start = -3.0; // below the spread table: bayesLife's look-up has no value
    let mut counts = BoundCounts::default();
    let plain = TrajectorySettings::new(9.0, 9.0);
    let r = generate_trajectory(
        &X,
        start,
        0.5,
        4,
        &plain,
        &mut stream(1, 0, Slot::Init),
        &mut counts,
    );
    assert_eq!(r, Err(start));
    let cv = TrajectorySettings {
        constant_variance: true,
        ..plain
    };
    let path = generate_trajectory(
        &X,
        start,
        0.5,
        4,
        &cv,
        &mut stream(1, 0, Slot::Init),
        &mut counts,
    )
    .unwrap();
    assert_eq!(path.len(), 4);
    // at a level in the table, the two differ only in the error's sd: omega s(e0) or omega
    let e0 = 60.0;
    let s = lifex_core::spread::lookup(e0).unwrap();
    let a = generate_trajectory(
        &X,
        e0,
        0.5,
        1,
        &plain,
        &mut stream(1, 0, Slot::Init),
        &mut counts,
    )
    .unwrap()[0];
    let b = generate_trajectory(
        &X,
        e0,
        0.5 * s,
        1,
        &cv,
        &mut stream(1, 0, Slot::Init),
        &mut counts,
    )
    .unwrap()[0];
    assert_eq!(a.to_bits(), b.to_bits());
}

#[test]
fn one_countrys_trajectories_are_the_draws_in_order() {
    let pars: Vec<DlPars> = (0..5)
        .map(|j| {
            let mut x = X;
            x[4] += 0.01 * j as f64;
            x
        })
        .collect();
    let omega = [0.4, 0.5, 0.6, 0.7, 0.8];
    let bound = Some(LowerBound {
        lower: 20.0,
        max_tries: 10,
    });
    let settings = TrajectorySettings {
        lower_bound: bound,
        ..TrajectorySettings::new(9.0, 9.0)
    };
    let (mut c1, mut c2) = (BoundCounts::default(), BoundCounts::default());
    let mut rng = stream(3, 0, Slot::Init);
    let traj =
        country_trajectories(7, &pars, &omega, 62.0, 30, &settings, &mut rng, &mut c1).unwrap();
    let mut rng = stream(3, 0, Slot::Init);
    for (j, x) in pars.iter().enumerate() {
        let path =
            generate_e0_trajectory(x, 62.0, omega[j], 30, 9.0, 9.0, bound, &mut rng, &mut c2)
                .unwrap();
        for (t, v) in path.iter().enumerate() {
            assert_eq!(traj[t][j].to_bits(), v.to_bits(), "year {t}, draw {j}");
        }
    }
    assert_eq!(c1, c2);
    assert_eq!(
        country_trajectories(
            7,
            &pars,
            &omega[..4],
            62.0,
            30,
            &settings,
            &mut rng,
            &mut c1
        ),
        Err(ProjectionError::DrawLengths { pars: 5, omega: 4 })
    );
}

/// Each starting-value setting reaches its own world parameter (a value that keeps the D's sum
/// within its limits, so nothing is scaled).
#[test]
fn every_starting_value_reaches_its_parameter() {
    let base = Options::annual();
    let model0 = Model::from_data(data(2), &base);
    let s0 = initial_state(&model0, 1, 0, 1);
    for (i, name) in Options::INI_NAMES.iter().enumerate() {
        let mut opts = base.clone();
        // the parameter's midpoint, moved a little
        let shifted: Vec<f64> = {
            let w = s0.world.to_array();
            let j = world_index(name);
            vec![w[j] * (1.0 + 0.01 * (i + 1) as f64)]
        };
        opts.set(name, &shifted).unwrap();
        let s = initial_state(&Model::from_data(data(2), &opts), 1, 0, 1);
        let (w0, w) = (s0.world.to_array(), s.world.to_array());
        for j in 0..13 {
            let expect = if j == world_index(name) {
                shifted[0]
            } else {
                w0[j]
            };
            assert_eq!(w[j], expect, "{name}: parameter {j}");
        }
    }
}

/// The position in `World::to_array` of the parameter a starting-value setting gives.
fn world_index(name: &str) -> usize {
    match name {
        "Triangle.ini.T1" => 0,
        "Triangle.ini.T2" => 1,
        "Triangle.ini.T3" => 2,
        "Triangle.ini.T4" => 3,
        "k.ini" => 4,
        "z.ini" => 5,
        "lambda.ini.T1" => 6,
        "lambda.ini.T2" => 7,
        "lambda.ini.T3" => 8,
        "lambda.ini.T4" => 9,
        "lambda.k.ini" => 10,
        "lambda.z.ini" => 11,
        "omega.ini" => 12,
        n => panic!("{n}"),
    }
}
