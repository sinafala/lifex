//! coda's diagnostics against coda 0.19-4.1 (scoping plan, section 6.6): Gelman-Rubin's point
//! estimate, the effective sample size and the order of the autoregression behind it.

mod common;
use common::{MaxDiff, load};
use lifex_core::diagnostics::{effective_size, effective_size_chains, gelman_psrf, spectrum0_ar};
use std::collections::BTreeMap;

#[test]
fn diagnostics_match_coda() {
    let s = load("diag_series.csv");
    let mut sets: BTreeMap<String, BTreeMap<usize, Vec<f64>>> = BTreeMap::new();
    for i in 0..s.len() {
        sets.entry(s.s(i, "set").to_string())
            .or_default()
            .entry(s.f(i, "chain") as usize)
            .or_default()
            .push(s.f(i, "value"));
    }
    let r = load("diag_results.csv");
    let (mut ess, mut psrf, mut tot) = (MaxDiff::default(), MaxDiff::default(), MaxDiff::default());
    let mut orders = 0;
    for i in 0..r.len() {
        let chains = &sets[r.s(i, "set")];
        let value = r.f(i, "value");
        let chain = r.f(i, "chain");
        match r.s(i, "what") {
            "ess" => ess.add(i, effective_size(&chains[&(chain as usize)]), value),
            "order" => {
                let (_, order) = spectrum0_ar(&chains[&(chain as usize)]);
                assert_eq!(order as f64, value, "row {i}: AR order");
                orders += 1;
            }
            "psrf" | "ess_total" => {
                let refs: Vec<&[f64]> = chains.values().map(|v| v.as_slice()).collect();
                if r.s(i, "what") == "psrf" {
                    psrf.add(i, gelman_psrf(&refs), value);
                } else {
                    tot.add(i, effective_size_chains(&refs), value);
                }
            }
            other => panic!("unknown statistic {other}"),
        }
    }
    eprintln!("AR orders: {orders} identical to coda's");
    ess.check("effectiveSize, one chain", 1e-10);
    tot.check("effectiveSize, chains", 1e-10);
    psrf.check("gelman.diag point estimate", 1e-12);
}
