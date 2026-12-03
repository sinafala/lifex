//! The data preparation of `run.e0.mcmc(annual = TRUE, my.e0.file = ...)`: bayesTFR's
//! `get.observed.time.matrix.and.regions` (the e0 matrix), bayesLife's `get.wpp.e0.data` (which
//! countries enter, in which order), `.do.part.e0.mcmc.meta.ini` (the annual gains, the outlier
//! rule and the spread) and `get.DLdata.for.estimation` (each country's observed gains).
//!
//! Not ported (not used by MDMx): the WPP data sets and their interpolation, supplemental data,
//! `country.overwrites`, the constant-variance option and subnational data.

use crate::dl::CountryData;
use crate::options::{CountryBounds, Options};
use crate::spread;
use thiserror::Error;

/// An e0 file in bayesLife's `my.e0.file` layout: one row per country, with its code, name,
/// include code (2: in the estimation; 1: prediction only; 0: left out), an optional
/// `last.observed` year, and one column per year (NaN = missing).
#[derive(Clone, Debug, Default)]
pub struct E0Table {
    pub codes: Vec<i64>,
    pub names: Vec<String>,
    pub include_codes: Vec<i32>,
    pub last_observed: Vec<Option<f64>>,
    /// The year columns, in file order.
    pub years: Vec<i32>,
    /// `values[i][j]`: country `i`, year `years[j]`.
    pub values: Vec<Vec<f64>>,
}

#[derive(Debug, Error, PartialEq)]
pub enum DataError {
    #[error("the e0 table has no year columns")]
    NoYears,
    #[error("the year columns must be consecutive and increasing ({0} follows {1})")]
    YearsNotConsecutive(i32, i32),
    #[error("start year {start} is after the last year of the data ({last})")]
    StartAfterData { start: i32, last: i32 },
    #[error("present year {present} is before the first year of the data ({first})")]
    PresentBeforeData { present: i32, first: i32 },
    #[error(
        "country {0}: include_code must be 0, 1 or 2 (lifex does not read WPP's include table)"
    )]
    IncludeCode(i64),
    #[error("country {0}: at least two data points must be observed")]
    TooFewObservations(i64),
    #[error("no country has include_code 1 or 2")]
    NoCountries,
    #[error("country {0} is not in the table")]
    MissingCountry(i64),
    #[error("country {code}, year {year}: e0 {value} is outside the spread table")]
    OutsideSpreadTable { code: i64, year: i32, value: f64 },
}

/// The prepared data of a run: what bayesLife's `meta` holds for the sampler.
#[derive(Clone, Debug)]
pub struct Prepared {
    /// The countries of the run: include code 2 (the estimation) first, then include code 1,
    /// each in file order.  bayesLife's sampler updates them all.
    pub codes: Vec<i64>,
    pub names: Vec<String>,
    /// How many of them have include code 2 (`nr.countries.estimation`).
    pub n_estimation: usize,
    /// The years of the e0 matrix, `start_year..=present_year` within the data.
    pub years: Vec<i32>,
    /// The e0 matrix, `e0[country][year index]`, NaN where not observed (after `last.observed`).
    pub e0: Vec<Vec<f64>>,
    /// Each country's observed years, as indices into `years` (`Tc.index`).
    pub observed: Vec<Vec<usize>>,
    /// Each country's gains, levels and spread (`DLdata`).
    pub data: Vec<CountryData>,
    pub bounds: Vec<CountryBounds>,
    /// The shape of omega's full conditional: (number of gains - 1) / 2 (`get.psi.shape`).
    pub psi_shape: f64,
}

impl Prepared {
    pub fn n_countries(&self) -> usize {
        self.codes.len()
    }
    pub fn n_observations(&self) -> usize {
        self.data.iter().map(|d| d.len()).sum()
    }
}

/// Prepares an e0 table for the annual model, as `run.e0.mcmc(annual = TRUE, my.e0.file = ...,
/// use.wpp.data = FALSE, start.year, present.year)` does.
pub fn prepare(
    table: &E0Table,
    start_year: i32,
    present_year: i32,
    opts: &Options,
) -> Result<Prepared, DataError> {
    if table.years.is_empty() {
        return Err(DataError::NoYears);
    }
    for w in table.years.windows(2) {
        if w[1] != w[0] + 1 {
            return Err(DataError::YearsNotConsecutive(w[1], w[0]));
        }
    }
    let first = table.years[0];
    let last = *table.years.last().unwrap();
    // bayesTFR: the start column is the year whose [y, y + 0.5) holds start.year; before the data
    // it is the first column, after it there is no matrix.  Likewise for present.year.
    let start_idx = if start_year < first {
        0
    } else if start_year > last {
        return Err(DataError::StartAfterData {
            start: start_year,
            last,
        });
    } else {
        (start_year - first) as usize
    };
    let present_idx = if present_year > last {
        table.years.len() - 1
    } else if present_year < first {
        return Err(DataError::PresentBeforeData {
            present: present_year,
            first,
        });
    } else {
        (present_year - first) as usize
    };
    let years: Vec<i32> = table.years[start_idx..=present_idx].to_vec();
    let nt = years.len();

    // countries: include code 2 in file order, then include code 1
    for (i, &ic) in table.include_codes.iter().enumerate() {
        if !(0..=2).contains(&ic) {
            return Err(DataError::IncludeCode(table.codes[i]));
        }
    }
    let order: Vec<usize> = (0..table.codes.len())
        .filter(|&i| table.include_codes[i] == 2)
        .chain((0..table.codes.len()).filter(|&i| table.include_codes[i] == 1))
        .collect();
    if order.is_empty() {
        return Err(DataError::NoCountries);
    }
    let n_estimation = order
        .iter()
        .filter(|&&i| table.include_codes[i] == 2)
        .count();

    let mut codes = Vec::with_capacity(order.len());
    let mut names = Vec::with_capacity(order.len());
    let mut e0 = Vec::with_capacity(order.len());
    let mut observed = Vec::with_capacity(order.len());
    let mut data = Vec::with_capacity(order.len());
    for &i in &order {
        let code = table.codes[i];
        // entries after last.observed (default: present.year) are not observed
        let last_obs = table.last_observed[i].unwrap_or(present_year as f64);
        let row: Vec<f64> = (0..nt)
            .map(|j| {
                if last_obs < years[j] as f64 {
                    f64::NAN
                } else {
                    table.values[i][start_idx + j]
                }
            })
            .collect();
        let obs: Vec<usize> = (0..nt).filter(|&j| !row[j].is_nan()).collect();
        if obs.len() < 2 {
            return Err(DataError::TooFewObservations(code));
        }
        // the annual gains d.ct, the outlier rule and the spread of the starting level
        let mut cd = CountryData::default();
        for t in 0..nt.saturating_sub(1) {
            let (e_a, e_b) = (row[t], row[t + 1]);
            if e_a.is_nan() || e_b.is_nan() {
                continue;
            }
            let d = e_b - e_a;
            if d < opts.outliers[0] || d > opts.outliers[1] {
                continue;
            }
            let s = spread::lookup(e_a).ok_or(DataError::OutsideSpreadTable {
                code,
                year: years[t],
                value: e_a,
            })?;
            cd.years.push(years[t]);
            cd.e0.push(e_a);
            cd.dct.push(d);
            cd.loess.push(s);
        }
        codes.push(code);
        names.push(table.names[i].clone());
        e0.push(row);
        observed.push(obs);
        data.push(cd);
    }
    let n_obs: usize = data.iter().map(|d| d.len()).sum();
    let bounds = vec![opts.country_bounds(); codes.len()];
    Ok(Prepared {
        codes,
        names,
        n_estimation,
        years,
        e0,
        observed,
        data,
        bounds,
        psi_shape: (n_obs as f64 - 1.0) / 2.0,
    })
}

/// Another e0 table (male e0, for the gap model) on a run's countries and years, as bayesLife's
/// `get.wpp.e0.data.for.countries` builds it: the run's countries in its order, its years,
/// entries after `last.observed` missing.
pub fn align(table: &E0Table, prepared: &Prepared) -> Result<Vec<Vec<f64>>, DataError> {
    let present = *prepared.years.last().expect("years");
    let mut out = Vec::with_capacity(prepared.codes.len());
    for &code in &prepared.codes {
        let i = table
            .codes
            .iter()
            .position(|&c| c == code)
            .ok_or(DataError::MissingCountry(code))?;
        let last = table.last_observed[i].unwrap_or(present as f64);
        let row = prepared
            .years
            .iter()
            .map(|&y| match table.years.iter().position(|&ty| ty == y) {
                Some(j) if (y as f64) <= last => table.values[i][j],
                _ => f64::NAN,
            })
            .collect();
        out.push(row);
    }
    Ok(out)
}

/// The data of a run with the populations that `run.e0.mcmc.extra` processes after the world
/// fit.  With a user's file and `use.wpp.data = FALSE`, bayesTFR counts every row of the file as
/// "replaced" (`do.read.un.file`), so `.extra.matrix.regions` processes every population of the
/// file that is not in the estimation, whether or not it was asked for: the prediction-only ones
/// (include code 1) already in the run are processed again, and those with include code 0 are
/// appended after the run's countries, in file order.  `extra` (the populations asked for) must
/// be among them.
pub fn prepare_with_extra(
    table: &E0Table,
    start_year: i32,
    present_year: i32,
    opts: &Options,
    extra: &[i64],
) -> Result<Prepared, DataError> {
    let mut main = prepare(table, start_year, present_year, opts)?;
    if extra.is_empty() {
        return Ok(main);
    }
    let mut sub = E0Table {
        years: table.years.clone(),
        ..Default::default()
    };
    if let Some(code) = extra.iter().find(|c| !table.codes.contains(c)) {
        return Err(DataError::MissingCountry(*code));
    }
    for (i, code) in table.codes.iter().enumerate() {
        if table.include_codes[i] == 0 && !main.codes.contains(code) {
            sub.codes.push(*code);
            sub.names.push(table.names[i].clone());
            sub.include_codes.push(2);
            sub.last_observed.push(table.last_observed[i]);
            sub.values.push(table.values[i].clone());
        }
    }
    if sub.codes.is_empty() {
        return Ok(main);
    }
    let ex = prepare(&sub, start_year, present_year, opts)?;
    main.codes.extend(ex.codes);
    main.names.extend(ex.names);
    main.e0.extend(ex.e0);
    main.observed.extend(ex.observed);
    main.data.extend(ex.data);
    main.bounds.extend(ex.bounds);
    Ok(main)
}
