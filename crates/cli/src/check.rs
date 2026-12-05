//! `lifex check`: what bayesLife's preparation would do with an e0 file, before any run.
//!
//! It reads the file as `run.e0.mcmc(annual = TRUE, my.e0.file = ..., use.wpp.data = FALSE)`
//! would, and reports the countries that enter the estimation, those predicted only and those
//! left out (with include code 3 noted), the years used, the gains and the outliers dropped,
//! the countries whose data end before the present year, and anything that would stop bayesLife.

use crate::input::{self, Format};
use lifex_core::data::{DataSettings, E0Table, prepare_data};
use lifex_core::options::Options;
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// `lifex check`'s inputs.
#[derive(Clone, Debug)]
pub struct CheckArgs {
    pub e0: PathBuf,
    pub format: Option<Format>,
    pub start_year: i32,
    pub present_year: i32,
    pub include_hiv_countries: bool,
    pub constant_variance: bool,
    pub country_overwrites: Option<PathBuf>,
    pub male: Option<PathBuf>,
    pub outliers: [f64; 2],
}

fn list(codes: &[i64]) -> String {
    const MAX: usize = 12;
    let mut s: Vec<String> = codes.iter().take(MAX).map(|c| c.to_string()).collect();
    if codes.len() > MAX {
        s.push(format!("... ({} in all)", codes.len()));
    }
    s.join(", ")
}

/// Runs the check, printing the report.  Returns whether bayesLife would accept the file.
pub fn check(a: &CheckArgs) -> Res<bool> {
    let (raw, format) = input::read_e0(&a.e0, a.format)?;
    println!(
        "{}: {} layout, {} rows, years {}-{}",
        a.e0.display(),
        format.name(),
        raw.codes.len(),
        raw.years.first().copied().unwrap_or(0),
        raw.years.last().copied().unwrap_or(0)
    );
    let mut problems: Vec<String> = Vec::new();
    if let Err(e) = input::check_include_codes(&raw, &a.e0) {
        problems.push(e.to_string());
    }
    let count = |c: i32| raw.include_codes.iter().filter(|&&x| x == c).count();
    println!(
        "include codes: {} with 2 (estimation), {} with 1 (prediction only), {} with 0 (left out), \
         {} with 3",
        count(2),
        count(1),
        count(0),
        count(3)
    );
    let (table, hiv) = input::resolve_include_codes(&raw, a.include_hiv_countries);
    if !hiv.is_empty() {
        println!(
            "  include code 3 (WPP's code for countries with a generalised HIV/AIDS epidemic): {}; \
             {}",
            list(&hiv),
            if a.include_hiv_countries {
                "they join the estimation in their place in the file (include_hiv_countries = true)"
            } else {
                "bayesLife leaves them out unless include_hiv_countries = true \
                 (mcmc.options$include.hiv.countries)"
            }
        );
    }
    let first = table.years.first().copied().unwrap_or(0);
    let last = table.years.last().copied().unwrap_or(0);
    println!(
        "window: start year {} and present year {}: the years {}-{} are used",
        a.start_year,
        a.present_year,
        a.start_year.max(first),
        a.present_year.min(last)
    );
    if a.start_year > first {
        println!(
            "  note: data before {} are not used (bayesLife drops them without a message; \
             bayesLife issue #15)",
            a.start_year
        );
    }
    if a.present_year < last {
        println!(
            "  note: data after the present year {} are not used in the estimation",
            a.present_year
        );
    }
    let mut opts = Options::annual();
    opts.outliers = a.outliers;
    if let Some(p) = &a.country_overwrites {
        match lifex_io::read_country_overwrites(p) {
            Ok(ow) => {
                let unknown: Vec<i64> = ow
                    .iter()
                    .map(|o| o.code)
                    .filter(|c| !table.codes.contains(c))
                    .collect();
                println!("country overwrites: {} rows", ow.len());
                if !unknown.is_empty() {
                    println!(
                        "  note: rows for countries not in the file are ignored, as in bayesLife: {}",
                        list(&unknown)
                    );
                }
                opts.country_overwrites = ow;
            }
            Err(e) => problems.push(e.to_string()),
        }
    }
    outliers_report(&table, a, &opts);
    if problems.is_empty() {
        let settings = DataSettings {
            constant_variance: a.constant_variance,
            ..DataSettings::new(a.start_year, a.present_year)
        };
        match prepare_data(&table, &settings, &opts) {
            Ok(p) => {
                println!(
                    "the run: {} countries, {} in the estimation (include code 2{}) and {} \
                     predicted only, estimation countries first, each group in file order",
                    p.n_countries(),
                    p.n_estimation,
                    if a.include_hiv_countries && !hiv.is_empty() {
                        " and 3"
                    } else {
                        ""
                    },
                    p.n_countries() - p.n_estimation
                );
                println!(
                    "  {} gains in all; omega's shape {}",
                    p.n_observations(),
                    p.psi_shape
                );
                let left: Vec<i64> = table
                    .codes
                    .iter()
                    .zip(&table.include_codes)
                    .filter(|(_, c)| **c == 0)
                    .map(|(c, _)| *c)
                    .collect();
                if !left.is_empty() {
                    println!(
                        "  left out of the fit: {} (`lifex extra` adds them after the world fit)",
                        list(&left)
                    );
                }
                let present = *p.years.last().expect("years");
                let early: Vec<String> = p
                    .codes
                    .iter()
                    .zip(&p.observed)
                    .filter(|(_, o)| p.years[*o.last().expect("observed")] < present)
                    .map(|(c, o)| format!("{c} ({})", p.years[*o.last().expect("observed")]))
                    .collect();
                if !early.is_empty() {
                    let shown: Vec<String> = early.iter().take(12).cloned().collect();
                    println!(
                        "  {} countries' data end before the present year; each is projected \
                         from its last observation and its missing years are filled by the \
                         projection's medians: {}{}",
                        early.len(),
                        shown.join(", "),
                        if early.len() > 12 { ", ..." } else { "" }
                    );
                }
                if let Some(m) = &a.male {
                    male_report(m, &p, &mut problems);
                }
            }
            Err(e) => problems.push(format!("bayesLife's preparation would stop: {e}")),
        }
    }
    if problems.is_empty() {
        println!("OK: bayesLife's annual model can run on this file");
        Ok(true)
    } else {
        for p in &problems {
            println!("PROBLEM: {p}");
        }
        Ok(false)
    }
}

/// The gains outside the outlier bounds, which bayesLife treats as missing.
fn outliers_report(table: &E0Table, a: &CheckArgs, opts: &Options) {
    let (lo, hi) = (opts.outliers[0], opts.outliers[1]);
    let mut found: Vec<String> = Vec::new();
    for (i, code) in table.codes.iter().enumerate() {
        if !matches!(table.include_codes[i], 1 | 2) {
            continue;
        }
        let last = table.last_observed[i].unwrap_or(a.present_year as f64);
        for j in 0..table.years.len().saturating_sub(1) {
            let (y0, y1) = (table.years[j], table.years[j + 1]);
            if y0 < a.start_year || y1 > a.present_year || (y1 as f64) > last {
                continue;
            }
            let (x0, x1) = (table.values[i][j], table.values[i][j + 1]);
            if x0.is_nan() || x1.is_nan() {
                continue;
            }
            let d = x1 - x0;
            if d < lo || d > hi {
                found.push(format!("{code} {y0}-{y1} ({d:+.2})"));
            }
        }
    }
    if found.is_empty() {
        println!("outliers: no gain outside [{lo}, {hi}]");
    } else {
        println!(
            "outliers: {} gains outside [{lo}, {hi}] are treated as missing: {}{}",
            found.len(),
            found
                .iter()
                .take(12)
                .cloned()
                .collect::<Vec<_>>()
                .join("; "),
            if found.len() > 12 { "; ..." } else { "" }
        );
    }
}

fn male_report(path: &Path, p: &lifex_core::data::Prepared, problems: &mut Vec<String>) {
    match input::read_e0(path, None) {
        Ok((t, _)) => {
            let missing: Vec<i64> = p
                .codes
                .iter()
                .filter(|c| !t.codes.contains(c))
                .copied()
                .collect();
            if missing.is_empty() {
                println!(
                    "male e0: {} covers every country of the run",
                    path.display()
                );
            } else {
                problems.push(format!(
                    "the male file {} has no row for {}",
                    path.display(),
                    list(&missing)
                ));
            }
        }
        Err(e) => problems.push(e.to_string()),
    }
}
