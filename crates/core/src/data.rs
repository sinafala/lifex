//! The data preparation of `run.e0.mcmc(annual = TRUE, my.e0.file = ...)`: bayesTFR's
//! `get.observed.time.matrix.and.regions` (the e0 matrix), bayesLife's `get.wpp.e0.data` (which
//! countries enter, in which order), `.do.part.e0.mcmc.meta.ini` (the annual gains, the outlier
//! rule, the spread or bayesLife's `constant.variance`, the supplemental gains) with
//! `.do.country.specific.ini` (each country's bounds, with `country.overwrites`), and
//! `get.DLdata.for.estimation` (each country's observed gains).
//!
//! Not ported: the WPP data sets and their interpolation, WPP's include tables (and so
//! `include.hiv.countries`) and subnational data.  Supplemental data, which bayesLife reads only
//! from WPP 2022 and later, are given as a table in the e0 file's layout
//! ([`DataSettings::supplemental`]).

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
    #[error("start year {start} is after present year {present}")]
    StartAfterPresent { start: i32, present: i32 },
    #[error(
        "the supplemental table's year columns must be consecutive and increasing ({0} follows {1})"
    )]
    SupplementalYearsNotConsecutive(i32, i32),
    #[error(
        "supplemental data for the populations added after the world fit are not supported \
         (bayesLife reads them only from WPP 2022 or later; through lifexR its own code \
         prepares them)"
    )]
    SupplementalWithExtra,
}

/// How an e0 table is prepared: `run.e0.mcmc`'s arguments that the data preparation reads.
#[derive(Clone, Copy, Debug)]
pub struct DataSettings<'a> {
    pub start_year: i32,
    pub present_year: i32,
    /// bayesLife's `constant.variance`: the spread of every gain is 1 instead of s(e0), in the
    /// estimation and in the trajectories (default false).
    pub constant_variance: bool,
    /// Supplemental data, as bayesLife reads them from WPP 2022 and later: e0 in years before the
    /// table's, in the e0 file's layout (its include codes are not read).
    pub supplemental: Option<&'a E0Table>,
}

impl DataSettings<'_> {
    /// bayesLife's defaults for a start and a present year: no constant variance, no
    /// supplemental data.
    pub fn new(start_year: i32, present_year: i32) -> Self {
        DataSettings {
            start_year,
            present_year,
            constant_variance: false,
            supplemental: None,
        }
    }
}

/// The supplemental data of a run (bayesLife's `meta$suppl.data`).  They enter only the
/// estimation: each country's supplemental gains, the last of them from its last supplemental
/// year to the first year of the run's e0 matrix, follow its other gains in [`Prepared::data`]
/// (`get.DLdata.for.estimation`) and count in omega's shape.
#[derive(Clone, Debug, PartialEq)]
pub struct Supplemental {
    /// The years of the supplemental matrix.
    pub years: Vec<i32>,
    /// Its rows, in the supplemental table's order: the run's country (an index into
    /// [`Prepared::codes`]) and its e0 by year (NaN where not observed).  Rows of countries not in
    /// the run, and rows with no observed value, are left out, as bayesTFR leaves them out.
    pub rows: Vec<(usize, Vec<f64>)>,
    /// How many of each country's gains, the last ones of its [`Prepared::data`], are
    /// supplemental.
    pub n_gains: Vec<usize>,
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
    /// Each country's gains, levels and spread (`DLdata`), its supplemental gains last.
    pub data: Vec<CountryData>,
    /// Each country's bounds (`meta$country.bounds`), with the options' `country.overwrites`.
    pub bounds: Vec<CountryBounds>,
    /// The shape of omega's full conditional: (number of gains - 1) / 2 (`get.psi.shape`).
    pub psi_shape: f64,
    /// bayesLife's `constant.variance` (`meta$constant.variance`): every spread is 1, and the
    /// trajectories' errors have sd omega.
    pub constant_variance: bool,
    pub supplemental: Option<Supplemental>,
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
/// use.wpp.data = FALSE, start.year, present.year)` does (bayesLife's defaults for the other
/// arguments: see [`prepare_data`]).
pub fn prepare(
    table: &E0Table,
    start_year: i32,
    present_year: i32,
    opts: &Options,
) -> Result<Prepared, DataError> {
    prepare_data(table, &DataSettings::new(start_year, present_year), opts)
}

/// Prepares an e0 table for the annual model with `run.e0.mcmc`'s data arguments
/// (`start.year`, `present.year`, `constant.variance`, and the supplemental data that WPP 2022
/// and later add) and the options' outlier bounds and `country.overwrites`.
pub fn prepare_data(
    table: &E0Table,
    settings: &DataSettings,
    opts: &Options,
) -> Result<Prepared, DataError> {
    let (start_year, present_year) = (settings.start_year, settings.present_year);
    if start_year > present_year {
        return Err(DataError::StartAfterPresent {
            start: start_year,
            present: present_year,
        });
    }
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
        let mut cd = CountryData::default();
        gains(
            &row,
            &years,
            code,
            opts,
            settings.constant_variance,
            &mut cd,
        )?;
        codes.push(code);
        names.push(table.names[i].clone());
        e0.push(row);
        observed.push(obs);
        data.push(cd);
    }
    let supplemental = match settings.supplemental {
        None => None,
        Some(sup) => match supplemental_matrix(sup, start_year, present_year, &codes)? {
            None => None,
            Some((syears, rows)) => {
                let mut n_gains = vec![0; codes.len()];
                for (c, srow) in &rows {
                    // the last supplemental gain reaches the first year of the run's matrix
                    let mut ext = srow.clone();
                    ext.push(e0[*c][0]);
                    let cv = settings.constant_variance;
                    n_gains[*c] += gains(&ext, &syears, codes[*c], opts, cv, &mut data[*c])?;
                }
                Some(Supplemental {
                    years: syears,
                    rows,
                    n_gains,
                })
            }
        },
    };
    let n_obs: usize = data.iter().map(|d| d.len()).sum();
    let bounds = codes.iter().map(|&c| opts.bounds_for(c)).collect();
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
        constant_variance: settings.constant_variance,
        supplemental,
    })
}

/// The annual gains of one row of e0 (`.do.part.e0.mcmc.meta.ini`), appended to `cd`: each
/// difference of two consecutive observed values that is not an outlier, with the spread of its
/// starting level (1 with constant variance); `years[t]` labels the gain from `row[t]`.  Returns
/// how many it appended.
fn gains(
    row: &[f64],
    years: &[i32],
    code: i64,
    opts: &Options,
    constant_variance: bool,
    cd: &mut CountryData,
) -> Result<usize, DataError> {
    let mut n = 0;
    for t in 0..row.len().saturating_sub(1) {
        let (e_a, e_b) = (row[t], row[t + 1]);
        if e_a.is_nan() || e_b.is_nan() {
            continue;
        }
        let d = e_b - e_a;
        if d < opts.outliers[0] || d > opts.outliers[1] {
            continue;
        }
        let s = if constant_variance {
            1.0
        } else {
            spread::lookup(e_a).ok_or(DataError::OutsideSpreadTable {
                code,
                year: years[t],
                value: e_a,
            })?
        };
        cd.years.push(years[t]);
        cd.e0.push(e_a);
        cd.dct.push(d);
        cd.loess.push(s);
        n += 1;
    }
    Ok(n)
}

/// The supplemental matrix as bayesTFR's `.get.suppl.matrix.and.regions` makes it: the table's
/// rows of the run's countries, in the table's order, on its years from the start year (or its
/// first year) to the present year (or its last year), entries after `last.observed` missing,
/// rows with no observed value left out.  `None` when no year or no row is left, where bayesTFR
/// has no supplemental data.
#[allow(clippy::type_complexity)]
fn supplemental_matrix(
    table: &E0Table,
    start_year: i32,
    present_year: i32,
    codes: &[i64],
) -> Result<Option<(Vec<i32>, Vec<(usize, Vec<f64>)>)>, DataError> {
    for w in table.years.windows(2) {
        if w[1] != w[0] + 1 {
            return Err(DataError::SupplementalYearsNotConsecutive(w[1], w[0]));
        }
    }
    let (Some(&first), Some(&last)) = (table.years.first(), table.years.last()) else {
        return Ok(None);
    };
    if start_year > last || present_year < first {
        return Ok(None);
    }
    let si = (start_year.max(first) - first) as usize;
    let pi = (present_year.min(last) - first) as usize;
    let years = table.years[si..=pi].to_vec();
    let mut rows = Vec::new();
    for (i, code) in table.codes.iter().enumerate() {
        let Some(c) = codes.iter().position(|x| x == code) else {
            continue;
        };
        let last_obs = table.last_observed[i].unwrap_or(present_year as f64);
        let row: Vec<f64> = (si..=pi)
            .map(|j| {
                if last_obs < table.years[j] as f64 {
                    f64::NAN
                } else {
                    table.values[i][j]
                }
            })
            .collect();
        if row.iter().all(|v| v.is_nan()) {
            continue;
        }
        rows.push((c, row));
    }
    Ok((!rows.is_empty()).then_some((years, rows)))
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
    let settings = DataSettings::new(start_year, present_year);
    prepare_data_with_extra(table, &settings, opts, extra)
}

/// [`prepare_with_extra`] with `run.e0.mcmc`'s data arguments.  `opts` should hold the
/// `country.overwrites` that `run.e0.mcmc.extra` uses, the world fit's merged with its own
/// ([`crate::options::merge_overwrites`]): bayesLife gives the populations it processes again,
/// and the appended ones, their bounds under those.  Supplemental data are refused
/// ([`DataError::SupplementalWithExtra`]).
pub fn prepare_data_with_extra(
    table: &E0Table,
    settings: &DataSettings,
    opts: &Options,
    extra: &[i64],
) -> Result<Prepared, DataError> {
    if settings.supplemental.is_some() {
        return Err(DataError::SupplementalWithExtra);
    }
    let mut main = prepare_data(table, settings, opts)?;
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
    // the appended populations under the run's settings (constant variance included)
    let ex = prepare_data(&sub, settings, opts)?;
    main.codes.extend(ex.codes);
    main.names.extend(ex.names);
    main.e0.extend(ex.e0);
    main.observed.extend(ex.observed);
    main.data.extend(ex.data);
    main.bounds.extend(ex.bounds);
    Ok(main)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(codes: &[i64], first_year: i32, rows: &[Vec<f64>]) -> E0Table {
        E0Table {
            codes: codes.to_vec(),
            names: codes.iter().map(|c| c.to_string()).collect(),
            include_codes: vec![2; codes.len()],
            last_observed: vec![None; codes.len()],
            years: (first_year..first_year + rows[0].len() as i32).collect(),
            values: rows.to_vec(),
        }
    }

    fn main_table() -> E0Table {
        table(
            &[1, 2],
            1950,
            &[vec![40.0, 40.5, 41.0, 41.6], vec![50.0, 50.2, 50.9, 51.0]],
        )
    }

    #[test]
    fn start_after_present_is_refused() {
        let s = DataSettings::new(1953, 1951);
        let e = prepare_data(&main_table(), &s, &Options::annual()).unwrap_err();
        assert_eq!(
            e,
            DataError::StartAfterPresent {
                start: 1953,
                present: 1951
            }
        );
    }

    #[test]
    fn supplemental_years_outside_the_window_give_no_supplemental_data() {
        let opts = Options::annual();
        let sup = table(&[1], 1940, &[vec![36.0, 36.4, 36.9]]);
        let plain = prepare(&main_table(), 1950, 1953, &opts).unwrap();
        // the supplemental years end before the start year, as bayesTFR finds no column
        let s = DataSettings {
            supplemental: Some(&sup),
            ..DataSettings::new(1950, 1953)
        };
        let p = prepare_data(&main_table(), &s, &opts).unwrap();
        assert!(p.supplemental.is_none());
        assert_eq!(p.data, plain.data);
        // within the window: two gains within 1940-1942 and the one to 1950 (40.0 - 36.9)
        let s = DataSettings {
            supplemental: Some(&sup),
            ..DataSettings::new(1940, 1953)
        };
        let p = prepare_data(&main_table(), &s, &opts).unwrap();
        let sp = p.supplemental.as_ref().unwrap();
        assert_eq!(sp.n_gains, [3, 0]);
        let d = &p.data[0];
        assert_eq!(&d.years[d.len() - 3..], [1940, 1941, 1942]);
        assert_eq!(d.dct[d.len() - 1], 40.0 - 36.9);
        assert_eq!(p.psi_shape, (p.n_observations() as f64 - 1.0) / 2.0);
        assert_eq!(
            prepare_data_with_extra(&main_table(), &s, &opts, &[]).unwrap_err(),
            DataError::SupplementalWithExtra
        );
    }

    #[test]
    fn constant_variance_reads_no_spread() {
        // a level below the spread table: bayesLife's spread look-up has no value there
        let t = table(&[1], 1950, &[vec![-2.0, -1.5, -1.0]]);
        let opts = Options::annual();
        assert!(matches!(
            prepare(&t, 1950, 1952, &opts),
            Err(DataError::OutsideSpreadTable { .. })
        ));
        let s = DataSettings {
            constant_variance: true,
            ..DataSettings::new(1950, 1952)
        };
        let p = prepare_data(&t, &s, &opts).unwrap();
        assert_eq!(p.data[0].loess, [1.0, 1.0]);
        assert!(p.constant_variance);
    }

    #[test]
    fn overwrites_give_each_country_its_bounds() {
        let mut opts = Options::annual();
        let mut ow = crate::options::CountryOverwrite::new(2);
        ow.low[0] = Some(5.0);
        opts.country_overwrites = vec![ow];
        let p = prepare(&main_table(), 1950, 1953, &opts).unwrap();
        assert_eq!(p.bounds[0], opts.country_bounds());
        assert_eq!(p.bounds[1].low[0], 5.0);
    }
}
