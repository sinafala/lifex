//! Geweke's joint-distribution test of the whole sweep (scoping plan, section 6.3).

use lifex_core::geweke::{GewekeConfig, run};
use lifex_core::mcmc::Kernel;

/// The seed: `s`, or `LIFEX_GEWEKE_SEED`.
fn seed(s: u64) -> u64 {
    std::env::var("LIFEX_GEWEKE_SEED")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(s)
}

/// The number of draws: `n`, or `LIFEX_GEWEKE_N` for longer runs.
fn draws(n: usize) -> usize {
    std::env::var("LIFEX_GEWEKE_N")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(n)
}

fn report(r: &lifex_core::geweke::GewekeResult) {
    for s in &r.stats {
        eprintln!(
            "{:<20} prior {:>12.6} ({:.1e})  sampler {:>12.6} ({:.1e})  z {:>6.2}",
            s.name, s.mean_mc, s.se_mc, s.mean_sc, s.se_sc, s.z
        );
    }
    eprintln!(
        "largest |z| {:.2} over {} statistics; {:.1} s; events {:?}",
        r.max_abs_z(),
        r.stats.len(),
        r.seconds,
        r.events
    );
}

/// The whole sweep, with sum limits that never bind: every moment must agree.
#[test]
fn sweep_passes_geweke_test() {
    let cfg = GewekeConfig::exactness(draws(400_000), seed(7));
    let r = run(&cfg).unwrap();
    report(&r);
    assert!(r.max_abs_z() < 4.5, "largest |z| = {}", r.max_abs_z());
}

/// The same with the exact kernel (bayesLife's C order).
#[test]
fn sweep_passes_geweke_test_exact_kernel() {
    let mut cfg = GewekeConfig::exactness(draws(200_000), 8);
    cfg.kernel = Kernel::Exact;
    let r = run(&cfg).unwrap();
    report(&r);
    assert!(r.max_abs_z() < 4.5, "largest |z| = {}", r.max_abs_z());
}

/// With bayesLife's own sum limits [30, 86], against the joint distribution that its
/// conditionals define (whole draws rejected when a country's D1..D4 sum is outside the limits).
/// This exercises the sum-limit paths: the bounds that depend on the other three values.
#[test]
fn sweep_passes_geweke_test_with_bayeslifes_sum_limits() {
    let mut cfg = GewekeConfig::exactness(draws(200_000), seed(9));
    cfg.opts.sum_triangle_lim = lifex_core::options::Options::annual().sum_triangle_lim;
    let r = run(&cfg).unwrap();
    report(&r);
    eprintln!(
        "prior draws rejected by the sum limits: {}",
        r.prior_sum_rejections
    );
    assert!(r.max_abs_z() < 4.5, "largest |z| = {}", r.max_abs_z());
}

/// With bayesLife's sum limits, against the stated hierarchical prior (each country redrawn
/// until its sum is within the limits): reports how far bayesLife's sampler is from that prior.
/// Asserts nothing.  Run with `--ignored`.
#[test]
#[ignore]
fn geweke_against_the_stated_prior() {
    let mut cfg = GewekeConfig::exactness(draws(400_000), 10);
    cfg.opts.sum_triangle_lim = lifex_core::options::Options::annual().sum_triangle_lim;
    cfg.prior_mode = lifex_core::geweke::PriorMode::PerCountry;
    let r = run(&cfg).unwrap();
    report(&r);
    eprintln!(
        "prior draws rejected by the sum limits: {}",
        r.prior_sum_rejections
    );
}
