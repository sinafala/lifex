//! The lifex program's behaviour where bayesLife defines the answer, against R's fixtures
//! (`fixtures/make_fixtures_cli.R` and `make_fixtures_negative.R`, R 4.5.3 with bayesLife 5.3-1):
//! include code 3 with and without `include.hiv.countries`, the populations `run.e0.mcmc.extra`
//! processes, the summaries `e0.predict` stores (also with NaN years), and `run.e0.mcmc.extra`'s
//! choice of posterior draws.  None of these depend on the platform's arithmetic, so they run
//! everywhere.

use lifex_cli::extra_cmd::posterior_index;
use lifex_cli::input::{read_e0, resolve_include_codes};
use lifex_cli::predict::summarise;
use lifex_cli::rundata::compose_extra;
use lifex_core::data::{DataSettings, prepare_data};
use lifex_core::options::Options;
use lifex_io::parse_r_number;
use std::collections::BTreeMap;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

#[test]
fn include_code_three_and_the_extra_step_follow_bayeslife() {
    let (mut table, _) = read_e0(&fixture("synth_e0.csv"), None).unwrap();
    for (i, c) in table.codes.iter().enumerate() {
        if *c == 90002 || *c == 90005 {
            table.include_codes[i] = 3;
        }
    }
    // R's runs: (case, stage) -> codes in order, and the estimation flags of the fit
    let mut r: BTreeMap<(String, String), Vec<(i64, bool)>> = BTreeMap::new();
    let mut rdr = csv::Reader::from_path(fixture("cli_include3.csv")).unwrap();
    for rec in rdr.records() {
        let rec = rec.unwrap();
        r.entry((rec[0].to_string(), rec[1].to_string()))
            .or_default()
            .push((rec[3].parse().unwrap(), &rec[4] == "TRUE"));
    }
    assert_eq!(r.len(), 4);
    let opts = Options::annual();
    let settings = DataSettings::new(1905, 1958);
    for (case, hiv) in [("default", false), ("hiv", true)] {
        let (resolved, codes3) = resolve_include_codes(&table, hiv);
        assert_eq!(codes3, [90002, 90005]);
        let p = prepare_data(&resolved, &settings, &opts).unwrap();
        let fit = &r[&(case.to_string(), "fit".to_string())];
        let ours: Vec<(i64, bool)> = p
            .codes
            .iter()
            .enumerate()
            .map(|(i, &c)| (c, i < p.n_estimation))
            .collect();
        assert_eq!(&ours, fit, "{case}: the run's populations");
        // run.e0.mcmc.extra(my.e0.file = the same file) on that run
        let mut full = p.clone();
        let c = compose_extra(&mut full, &table, &settings, &opts).unwrap();
        let processed: Vec<i64> = c
            .replace
            .iter()
            .chain(&c.new)
            .map(|&i| full.codes[i])
            .collect();
        let rx: Vec<i64> = r[&(case.to_string(), "extra".to_string())]
            .iter()
            .map(|x| x.0)
            .collect();
        assert_eq!(
            processed, rx,
            "{case}: the populations the extra step processes"
        );
        eprintln!("{case}: fit {:?}; extra {:?}", p.codes, processed);
    }
}

/// `summarise` on R's trajectories (`traj_file`) against R's quantiles, means and standard
/// deviations: every value bit-identical, NaN where R's is NA or NaN.  Returns the number of
/// values compared.
fn summaries_against_r(traj_file: &str, quantiles_file: &str, mean_sd_file: &str) -> usize {
    // R's trajectories (17 digits, read exactly) by country and year
    let mut traj: BTreeMap<i64, BTreeMap<i32, Vec<(usize, f64)>>> = BTreeMap::new();
    let mut rdr = csv::Reader::from_path(fixture(traj_file)).unwrap();
    for rec in rdr.records() {
        let rec = rec.unwrap();
        let code = parse_r_number(&rec[0]).unwrap() as i64;
        let year = parse_r_number(&rec[1]).unwrap() as i32;
        let j = parse_r_number(&rec[2]).unwrap() as usize;
        let v = parse_r_number(&rec[3]).unwrap();
        traj.entry(code)
            .or_default()
            .entry(year)
            .or_default()
            .push((j, v));
    }
    let mut ours: BTreeMap<(i64, i32), lifex_cli::predict::YearSummary> = BTreeMap::new();
    for (code, by_year) in &traj {
        let years: Vec<i32> = by_year.keys().copied().collect();
        let rows: Vec<Vec<f64>> = by_year
            .values()
            .map(|v| {
                let mut v = v.clone();
                v.sort_by_key(|x| x.0);
                v.into_iter().map(|x| x.1).collect()
            })
            .collect();
        for s in summarise(&years, &rows) {
            ours.insert((*code, s.year), s);
        }
    }
    let (mut n, mut identical) = (0, 0);
    let mut rdr = csv::Reader::from_path(fixture(quantiles_file)).unwrap();
    for rec in rdr.records() {
        let rec = rec.unwrap();
        let key = (
            parse_r_number(&rec[0]).unwrap() as i64,
            parse_r_number(&rec[1]).unwrap() as i32,
        );
        let p = parse_r_number(&rec[2]).unwrap();
        let v = parse_r_number(&rec[3]).unwrap();
        let k = lifex_cli::predict::QUANTILES
            .iter()
            .position(|&q| q == p)
            .unwrap_or_else(|| panic!("quantile {p}"));
        let o = ours[&key].q[k];
        n += 1;
        if o.to_bits() == v.to_bits() || (o.is_nan() && v.is_nan()) {
            identical += 1;
        } else {
            panic!("{key:?} quantile {p}: lifex {o:e}, R {v:e}");
        }
    }
    let mut rdr = csv::Reader::from_path(fixture(mean_sd_file)).unwrap();
    for rec in rdr.records() {
        let rec = rec.unwrap();
        let key = (
            parse_r_number(&rec[0]).unwrap() as i64,
            parse_r_number(&rec[1]).unwrap() as i32,
        );
        let (m, s) = (
            parse_r_number(&rec[2]).unwrap(),
            parse_r_number(&rec[3]).unwrap(),
        );
        let o = &ours[&key];
        let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
        assert!(same(o.mean, m), "{key:?} mean: lifex {:e}, R {m:e}", o.mean);
        assert!(same(o.sd, s), "{key:?} sd: lifex {:e}, R {s:e}", o.sd);
        n += 2;
        identical += 2;
    }
    eprintln!("{traj_file}: e0.predict's summaries, {n} values, {identical} bit-identical to R's");
    n
}

#[test]
fn prediction_summaries_are_bayeslifes() {
    let n = summaries_against_r(
        "predict_synth.csv",
        "cli_predict_quantiles.csv",
        "cli_predict_mean_sd.csv",
    );
    assert_eq!(n, 3162 + 2 * 186);
}

/// A prediction whose trajectories of one population fall below e0 0 in the year before the last
/// (`fixtures/make_fixtures_negative.R`, case P): bayesLife leaves 17 last years NaN and its
/// summaries drop them (`na.rm = TRUE`); lifex's summaries of R's trajectories are R's.
#[test]
fn prediction_summaries_without_the_nan_years_are_bayeslifes() {
    let n = summaries_against_r(
        "negative_predict.csv",
        "negative_predict_quantiles.csv",
        "negative_predict_mean_sd.csv",
    );
    assert_eq!(n, 7 * 3 * 17 + 2 * 7 * 3);
}

#[test]
fn extra_steps_posterior_draws_are_bayeslifes() {
    let mut rdr = csv::Reader::from_path(fixture("cli_post_idx.csv")).unwrap();
    let mut n = 0;
    for rec in rdr.records() {
        let rec = rec.unwrap();
        let total: usize = rec[0].parse().unwrap();
        let thin: u64 = rec[1].parse().unwrap();
        let mcthin: u64 = rec[2].parse().unwrap();
        let ours = posterior_index(total, thin, mcthin);
        if &rec[3] == "error" {
            assert!(ours.is_err(), "{total} {thin} {mcthin}");
        } else {
            let r: Vec<usize> = rec[3].split(';').map(|x| x.parse().unwrap()).collect();
            assert_eq!(ours.unwrap(), r, "{total} {thin} {mcthin}");
        }
        n += 1;
    }
    assert_eq!(n, 48);
}
