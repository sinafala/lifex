//! The data preparation against bayesLife's own (scoping plan, section 6.1): the countries and
//! their order, each country's annual gains, levels and spread, the observed years, the bounds
//! and omega's shape, compared exactly (bit for bit) with what bayesLife 5.3-1 prepares.

use lifex_core::data::prepare;
use lifex_core::options::Options;
use lifex_io::read_e0_table;
use std::collections::HashMap;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

fn num(s: &str) -> f64 {
    lifex_io::parse_r_number(s).unwrap()
}

fn rows(name: &str) -> (Vec<String>, Vec<Vec<String>>) {
    let mut r = csv::Reader::from_path(fixture(name)).unwrap();
    let h = r.headers().unwrap().iter().map(String::from).collect();
    let rows = r
        .records()
        .map(|x| x.unwrap().iter().map(String::from).collect())
        .collect();
    (h, rows)
}

fn check(prefix: &str, input: &str, start: i32, present: i32) {
    let table = read_e0_table(&fixture(input)).unwrap();
    let opts = Options::annual();
    let p = prepare(&table, start, present, &opts).unwrap();

    // summary counts
    let (_, s) = rows(&format!("{prefix}_summary.csv"));
    let smry: HashMap<String, f64> = s.iter().map(|r| (r[0].clone(), num(&r[1]))).collect();
    assert_eq!(p.n_countries() as f64, smry["nr_countries"]);
    assert_eq!(p.n_estimation as f64, smry["nr_countries_estimation"]);
    assert_eq!(p.years.len() as f64, smry["years"]);
    assert_eq!(p.years[0] as f64, smry["first_year"]);
    assert_eq!(*p.years.last().unwrap() as f64, smry["last_year"]);
    assert_eq!(p.n_observations() as f64, smry["observations"]);
    assert_eq!(p.psi_shape.to_bits(), smry["psi_shape"].to_bits());

    // each country's gains, in order: the country order is checked by the row order
    let (h, d) = rows(&format!("{prefix}_dldata.csv"));
    let col = |n: &str| h.iter().position(|x| x == n).unwrap();
    let (cc, cy, ce, cd, cl) = (
        col("country_code"),
        col("year"),
        col("e0"),
        col("dct"),
        col("loess"),
    );
    let mut k = 0;
    for (j, code) in p.codes.iter().enumerate() {
        let cdata = &p.data[j];
        for t in 0..cdata.len() {
            let r = &d[k];
            assert_eq!(num(&r[cc]) as i64, *code, "row {k}");
            assert_eq!(num(&r[cy]) as i32, cdata.years[t], "row {k}");
            assert_eq!(cdata.e0[t].to_bits(), num(&r[ce]).to_bits(), "row {k} e0");
            assert_eq!(cdata.dct[t].to_bits(), num(&r[cd]).to_bits(), "row {k} dct");
            assert_eq!(
                cdata.loess[t].to_bits(),
                num(&r[cl]).to_bits(),
                "row {k} loess"
            );
            k += 1;
        }
    }
    assert_eq!(k, d.len(), "R has more gains than lifex");

    // the observed years
    let (_, o) = rows(&format!("{prefix}_observed.csv"));
    let mut k = 0;
    for (j, code) in p.codes.iter().enumerate() {
        for &yi in &p.observed[j] {
            assert_eq!(num(&o[k][0]) as i64, *code);
            assert_eq!(num(&o[k][1]) as i32, p.years[yi], "observed row {k}");
            k += 1;
        }
    }
    assert_eq!(k, o.len());
    eprintln!(
        "{prefix}: {} countries ({} in the estimation), {} years, {} gains, {} observed values: identical to bayesLife",
        p.n_countries(),
        p.n_estimation,
        p.years.len(),
        p.n_observations(),
        k
    );
}

#[test]
fn wpp2019_prepared_data_is_identical() {
    check("wpp2019", "wpp2019_e0F_annual.csv", 1950, 2020);
}

#[test]
fn wpp2019_bounds_are_identical() {
    let table = read_e0_table(&fixture("wpp2019_e0F_annual.csv")).unwrap();
    let p = prepare(&table, 1950, 2020, &Options::annual()).unwrap();
    let (h, b) = rows("wpp2019_bounds.csv");
    assert_eq!(b.len(), p.n_countries());
    for (j, r) in b.iter().enumerate() {
        assert_eq!(num(&r[0]) as i64, p.codes[j]);
        for (c, name) in h.iter().enumerate().skip(1) {
            let (i, is_low) = match name.as_str() {
                n if n.starts_with("Triangle_") => {
                    (n[9..10].parse::<usize>().unwrap() - 1, n.ends_with("low"))
                }
                n if n.starts_with("k.c") => (4, n.ends_with("low")),
                n if n.starts_with("z.c") => (5, n.ends_with("low")),
                n => panic!("unexpected column {n}"),
            };
            let ours = if is_low {
                p.bounds[j].low[i]
            } else {
                p.bounds[j].up[i]
            };
            assert_eq!(
                ours.to_bits(),
                num(&r[c]).to_bits(),
                "{name}, country {}",
                p.codes[j]
            );
        }
    }
}

#[test]
fn synthetic_prepared_data_is_identical() {
    // gaps, outliers, include codes 0-2, last.observed, a window inside the data
    check("synth", "synth_e0.csv", 1905, 1958);
}
