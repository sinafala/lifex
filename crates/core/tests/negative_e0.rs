//! Female trajectories that fall below e0 0, against bayesLife's `generate.e0.trajectory` run with
//! R's generator (`fixtures/make_fixtures_negative.R`, case G: from `set.seed(s)`, five draws of
//! four years in one stream, for s = 1, ..., 60).  Below 0 in the third year, bayesLife leaves
//! the fourth NaN, draws no number for it and warns "NAs produced"; below 0 earlier, it stops.
//! lifex does the same by default, and stops in both cases with the fix `stop_negative_e0`.

mod common;
use common::{load, num};
use lifex_core::projection::{BoundCounts, TrajectorySettings, generate_trajectory};
use lifex_core::rrng::RRng;
use std::collections::BTreeMap;

const X: [f64; 6] = [10.0, 40.0, 10.0, 20.0, 0.2, 0.05];

/// R's outcome for one seed: the draws it completed, its warnings, whether it stopped, and each
/// completed draw's four years.
struct RSeed {
    draws: usize,
    nan_warnings: u64,
    stopped: bool,
    years: BTreeMap<usize, Vec<f64>>,
}

fn r_seeds() -> BTreeMap<i32, RSeed> {
    let o = load("negative_generator_outcome.csv");
    let mut out = BTreeMap::new();
    for i in 0..o.len() {
        let err = o.s(i, "error");
        assert!(
            err.is_empty() || err == "NA/NaN/Inf in foreign function call (arg 2)",
            "R's error: {err}"
        );
        out.insert(
            o.f(i, "seed") as i32,
            RSeed {
                draws: o.f(i, "draws") as usize,
                nan_warnings: o.f(i, "nan_warnings") as u64,
                stopped: !err.is_empty(),
                years: BTreeMap::new(),
            },
        );
    }
    let g = load("negative_generator.csv");
    for i in 0..g.len() {
        let s = out.get_mut(&(g.f(i, "seed") as i32)).unwrap();
        s.years
            .entry(g.f(i, "draw") as usize)
            .or_default()
            .push(num(g.s(i, "value")));
    }
    out
}

/// One seed's draws as lifex makes them: the completed draws, and whether the loop stopped.
fn run(
    seed: i32,
    settings: &TrajectorySettings,
    counts: &mut BoundCounts,
) -> (Vec<Vec<f64>>, bool) {
    let mut rng = RRng::set_seed(seed);
    let mut done = Vec::new();
    for _ in 0..5 {
        match generate_trajectory(&X, 1.5, 2.0, 4, settings, &mut rng, counts) {
            Ok(path) => done.push(path),
            Err(level) => {
                assert!(level < 0.0, "stopped at e0 {level}");
                return (done, true);
            }
        }
    }
    (done, false)
}

/// Equal to R's value: bit for bit on Apple Silicon, where lifex reproduces R's arithmetic;
/// elsewhere within 1e-12 (the system's `exp` may differ in the last bit), NaN where R's is NaN.
fn same(a: f64, b: f64) -> bool {
    if a.is_nan() || b.is_nan() {
        return a.is_nan() && b.is_nan();
    }
    if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
        a.to_bits() == b.to_bits()
    } else {
        (a - b).abs() <= 1e-12 * b.abs().max(1.0)
    }
}

#[test]
fn a_trajectory_below_zero_the_year_before_its_last_is_nan_in_its_last_as_in_r() {
    let r = r_seeds();
    assert_eq!(r.len(), 60);
    let settings = TrajectorySettings::new(9.0, 9.0);
    let (mut values, mut nan, mut stopped, mut after_nan) = (0, 0, 0, 0);
    for (&seed, rs) in &r {
        let mut counts = BoundCounts::default();
        let (done, stop) = run(seed, &settings, &mut counts);
        assert_eq!(done.len(), rs.draws, "seed {seed}: draws completed");
        assert_eq!(stop, rs.stopped, "seed {seed}: stopped");
        assert_eq!(counts.nan, rs.nan_warnings, "seed {seed}: R's warnings");
        let mut seen_nan = false;
        for (j, path) in done.iter().enumerate() {
            let rp = &rs.years[&(j + 1)];
            for (t, (&a, &b)) in path.iter().zip(rp).enumerate() {
                assert!(
                    same(a, b),
                    "seed {seed}, draw {}, year {}: lifex {a:e}, R {b:e}",
                    j + 1,
                    t + 1
                );
                values += 1;
            }
            // the draws after a NaN year follow R's: the NaN year drew no number
            if seen_nan {
                after_nan += 1;
            }
            if path[3].is_nan() {
                assert!(path[2] < 0.0 && path[..3].iter().all(|v| !v.is_nan()));
                seen_nan = true;
                nan += 1;
            }
        }
        stopped += usize::from(stop);
    }
    eprintln!(
        "{values} trajectory values equal to R's ({nan} NaN last years, {after_nan} draws after \
         one); {stopped} of 60 streams stopped where R stops"
    );
    assert_eq!(nan, 19);
    assert!(after_nan > 0 && stopped == 45);
}

#[test]
fn the_fix_stop_negative_e0_stops_where_r_leaves_nan() {
    let r = r_seeds();
    let settings = TrajectorySettings {
        stop_negative_e0: true,
        ..TrajectorySettings::new(9.0, 9.0)
    };
    for (&seed, rs) in &r {
        let mut counts = BoundCounts::default();
        let (done, stop) = run(seed, &settings, &mut counts);
        assert_eq!(counts.nan, 0);
        // the first draw R left NaN in its last year is where the fix stops, if R did not stop
        // earlier; the draws before it are R's
        let first_nan = (1..=rs.draws).find(|j| rs.years[j][3].is_nan());
        match first_nan {
            Some(j) => {
                assert!(stop, "seed {seed}: the fix stops");
                assert_eq!(done.len(), j - 1, "seed {seed}: at R's first NaN draw");
            }
            None => {
                assert_eq!(stop, rs.stopped, "seed {seed}");
                assert_eq!(done.len(), rs.draws, "seed {seed}");
            }
        }
        for (j, path) in done.iter().enumerate() {
            for (&a, &b) in path.iter().zip(&rs.years[&(j + 1)]) {
                assert!(same(a, b), "seed {seed}, draw {}", j + 1);
            }
        }
    }
}
