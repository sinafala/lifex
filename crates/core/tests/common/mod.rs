//! Reading the R fixtures in `fixtures/` (written by `fixtures/make_fixtures.R`).
#![allow(dead_code)]

use std::path::PathBuf;

pub fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

/// A CSV fixture: its header and rows as strings.
pub struct Table {
    pub headers: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

impl Table {
    pub fn col(&self, name: &str) -> usize {
        self.headers
            .iter()
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    }
    pub fn s(&self, row: usize, name: &str) -> &str {
        &self.rows[row][self.col(name)]
    }
    pub fn f(&self, row: usize, name: &str) -> f64 {
        num(self.s(row, name))
    }
    pub fn len(&self) -> usize {
        self.rows.len()
    }
}

/// A number as R writes it.
pub fn num(s: &str) -> f64 {
    match s.trim() {
        "NA" | "NaN" | "" => f64::NAN,
        "Inf" => f64::INFINITY,
        "-Inf" => f64::NEG_INFINITY,
        t => t.parse().unwrap_or_else(|e| panic!("'{t}': {e}")),
    }
}

pub fn load(name: &str) -> Table {
    let path = fixture_path(name);
    let mut rdr = csv::Reader::from_path(&path).unwrap_or_else(|e| panic!("{path:?}: {e}"));
    let headers = rdr.headers().unwrap().iter().map(String::from).collect();
    let rows = rdr
        .records()
        .map(|r| r.unwrap().iter().map(String::from).collect())
        .collect();
    Table { headers, rows }
}

/// The relative difference of `a` from the reference `b`: 0 when both are equal (infinities and
/// NaN included), else |a - b| / |b| (|a - b| when b = 0).
pub fn rel_diff(a: f64, b: f64) -> f64 {
    if a == b || (a.is_nan() && b.is_nan()) {
        return 0.0;
    }
    if !a.is_finite() || !b.is_finite() {
        return f64::INFINITY;
    }
    let d = (a - b).abs();
    if b == 0.0 { d } else { d / b.abs() }
}

/// Tracks the largest relative difference and where it occurred.
#[derive(Default)]
pub struct MaxDiff {
    pub max: f64,
    pub at: usize,
    pub n: usize,
    pub exact: usize,
}

impl MaxDiff {
    pub fn add(&mut self, i: usize, a: f64, b: f64) {
        let d = rel_diff(a, b);
        self.n += 1;
        if d == 0.0 && (a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())) {
            self.exact += 1;
        }
        if d > self.max || d.is_nan() {
            self.max = d;
            self.at = i;
        }
    }
    pub fn check(&self, what: &str, tol: f64) {
        eprintln!(
            "{what}: {} values, {} bit-identical, largest relative difference {:.3e} (row {})",
            self.n, self.exact, self.max, self.at
        );
        assert!(
            self.max <= tol,
            "{what}: {:.3e} > {tol:.0e} at row {}",
            self.max,
            self.at
        );
    }
}
