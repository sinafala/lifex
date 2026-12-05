//! A user's e0 data: bayesLife's `my.e0.file` layout ("wide": one row per country, one column per
//! year) or a long CSV (one row per country and year), and bayesLife's include codes.

use lifex_core::data::E0Table;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// The layout of an e0 file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Format {
    /// bayesLife's `my.e0.file`: `country_code`, `name`, `include_code`, optional
    /// `last.observed`, one column per year; tab-separated, or comma-separated for `.csv`.
    Wide,
    /// `country_code`, `name`, `include_code`, `year`, `e0` (and optionally `last.observed`), one
    /// row per country and year, comma-separated.
    Long,
}

impl Format {
    pub fn name(self) -> &'static str {
        match self {
            Format::Wide => "wide",
            Format::Long => "long",
        }
    }
}

/// The layout of a file: the one given, or the long layout if its header has `year` and `e0`
/// columns and no year columns, else the wide one.
pub fn detect(path: &Path, given: Option<Format>) -> Res<Format> {
    if let Some(f) = given {
        return Ok(f);
    }
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let first = text.lines().next().unwrap_or("");
    let delim = if is_csv(path) { ',' } else { '\t' };
    let cols: Vec<String> = first
        .split(delim)
        .map(|c| c.trim().trim_matches('"').to_string())
        .collect();
    let has = |n: &str| cols.iter().any(|c| c == n);
    let year_cols = cols
        .iter()
        .any(|c| c.len() == 4 && c.bytes().all(|b| b.is_ascii_digit()));
    Ok(if has("year") && has("e0") && !year_cols {
        Format::Long
    } else {
        Format::Wide
    })
}

fn is_csv(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("csv"))
}

/// Reads an e0 file in either layout.
pub fn read_e0(path: &Path, format: Option<Format>) -> Res<(E0Table, Format)> {
    let f = detect(path, format)?;
    let t = match f {
        Format::Wide => lifex_io::read_e0_table(path)?,
        Format::Long => read_long(path)?,
    };
    Ok((t, f))
}

/// Reads a long e0 file: `country_code`, `name` (or `country`), `include_code`, `year`, `e0`, and
/// optionally `last.observed` (or `last_observed`); comma-separated, or tab-separated for a file
/// that does not end in `.csv`.  The countries keep the order of their first rows (bayesLife
/// takes the estimation countries in file order); the years run from the earliest to the latest
/// in the file, a country's missing years missing.  A country's name, include code and
/// `last.observed` must be the same on all its rows.
pub fn read_long(path: &Path) -> Res<E0Table> {
    let err = |msg: String| -> Box<dyn std::error::Error + Send + Sync> {
        format!("{}: {msg}", path.display()).into()
    };
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(if is_csv(path) { b',' } else { b'\t' })
        .from_path(path)
        .map_err(|e| err(e.to_string()))?;
    let headers = rdr.headers().map_err(|e| err(e.to_string()))?.clone();
    let find = |n: &str| headers.iter().position(|h| h == n);
    let need = |n: &str| find(n).ok_or_else(|| err(format!("no {n} column")));
    let i_code = need("country_code")?;
    let i_incl = find("include_code").ok_or_else(|| {
        err(
            "no include_code column (lifex does not read WPP's include table: give 2 for the \
             estimation, 1 for prediction only, 0 to leave a country out)"
                .into(),
        )
    })?;
    let i_year = need("year")?;
    let i_e0 = need("e0")?;
    let i_name = find("name").or_else(|| find("country"));
    let i_last = find("last.observed").or_else(|| find("last_observed"));

    struct Country {
        name: String,
        incl: i32,
        last: Option<f64>,
        values: HashMap<i32, f64>,
    }
    let mut order: Vec<i64> = Vec::new();
    let mut by_code: HashMap<i64, Country> = HashMap::new();
    let (mut ymin, mut ymax) = (i32::MAX, i32::MIN);
    for (line, rec) in rdr.records().enumerate() {
        let rec = rec.map_err(|e| err(e.to_string()))?;
        let row = line + 2;
        let num = |i: usize| -> Res<f64> {
            lifex_io::parse_r_number(rec.get(i).unwrap_or(""))
                .map_err(|e| err(format!("row {row}: {e}")))
        };
        let whole = |i: usize, what: &str| -> Res<i64> {
            let v = num(i)?;
            if v.is_finite() && v.fract() == 0.0 {
                Ok(v as i64)
            } else {
                Err(err(format!("row {row}: bad {what}")))
            }
        };
        let code = whole(i_code, "country_code")?;
        let incl = whole(i_incl, "include_code")? as i32;
        let year = whole(i_year, "year")? as i32;
        let e0 = num(i_e0)?;
        let name = i_name.and_then(|i| rec.get(i)).unwrap_or("").to_string();
        let last = match i_last {
            Some(i) => {
                let v = num(i)?;
                (!v.is_nan()).then_some(v)
            }
            None => None,
        };
        let c = by_code.entry(code).or_insert_with(|| {
            order.push(code);
            Country {
                name: name.clone(),
                incl,
                last,
                values: HashMap::new(),
            }
        });
        if c.name != name || c.incl != incl || c.last != last {
            return Err(err(format!(
                "row {row}: country {code}'s name, include_code or last.observed differs from its \
                 first row"
            )));
        }
        if c.values.insert(year, e0).is_some() {
            return Err(err(format!(
                "row {row}: country {code} has year {year} twice"
            )));
        }
        ymin = ymin.min(year);
        ymax = ymax.max(year);
    }
    if order.is_empty() {
        return Err(err("no rows".into()));
    }
    let years: Vec<i32> = (ymin..=ymax).collect();
    let mut t = E0Table {
        years: years.clone(),
        ..Default::default()
    };
    for code in order {
        let c = &by_code[&code];
        t.codes.push(code);
        t.names.push(c.name.clone());
        t.include_codes.push(c.incl);
        t.last_observed.push(c.last);
        t.values.push(
            years
                .iter()
                .map(|y| c.values.get(y).copied().unwrap_or(f64::NAN))
                .collect(),
        );
    }
    Ok(t)
}

/// bayesLife's include code 3 (bayesTFR's `read.UNlocations` and bayesLife's
/// `get.wpp.e0.data`): a country with code 3 (WPP's code for countries with a generalised HIV/AIDS
/// epidemic) is left out, like code 0, unless `include_hiv_countries` (bayesLife's
/// `mcmc.options$include.hiv.countries`) is true; then it joins the estimation, like code 2, in
/// its place in the file.  Returns the table with every code 3 replaced, and the codes of the
/// countries that had it.
pub fn resolve_include_codes(table: &E0Table, include_hiv_countries: bool) -> (E0Table, Vec<i64>) {
    let mut t = table.clone();
    let mut hiv = Vec::new();
    for (i, c) in t.include_codes.iter_mut().enumerate() {
        if *c == 3 {
            hiv.push(table.codes[i]);
            *c = if include_hiv_countries { 2 } else { 0 };
        }
    }
    (t, hiv)
}

/// Checks the include codes lifex reads: 0, 1, 2 and 3.  bayesLife takes a negative code from
/// WPP's include table, which lifex does not ship.
pub fn check_include_codes(table: &E0Table, path: &Path) -> Res<()> {
    let bad: Vec<String> = table
        .codes
        .iter()
        .zip(&table.include_codes)
        .filter(|(_, c)| !(0..=3).contains(*c))
        .map(|(code, c)| format!("{code} ({c})"))
        .collect();
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{}: include_code must be 0 (left out), 1 (prediction only), 2 (estimation) or 3 \
             (HIV/AIDS countries, left out unless include_hiv_countries = true); lifex does not \
             read WPP's include table, which bayesLife consults for negative codes.  Countries: {}",
            path.display(),
            bad.join(", ")
        )
        .into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(dir: &Path, name: &str, text: &str) -> std::path::PathBuf {
        let p = dir.join(name);
        std::fs::write(&p, text).unwrap();
        p
    }

    #[test]
    fn long_and_wide_give_the_same_table() {
        let dir = std::env::temp_dir().join(format!("lifex-input-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let wide = write(
            &dir,
            "w.csv",
            "country_code,name,include_code,last.observed,1950,1951,1952\n\
             7,Seven,2,1951,40.5,41,NA\n3,Three,1,,50,50.25,51\n",
        );
        let long = write(
            &dir,
            "l.csv",
            "country_code,name,include_code,last.observed,year,e0\n\
             7,Seven,2,1951,1950,40.5\n3,Three,1,,1952,51\n7,Seven,2,1951,1951,41\n\
             3,Three,1,,1950,50\n3,Three,1,,1951,50.25\n",
        );
        let (w, fw) = read_e0(&wide, None).unwrap();
        let (l, fl) = read_e0(&long, None).unwrap();
        assert_eq!((fw, fl), (Format::Wide, Format::Long));
        assert_eq!(w.codes, l.codes);
        assert_eq!(w.names, l.names);
        assert_eq!(w.include_codes, l.include_codes);
        assert_eq!(w.last_observed, l.last_observed);
        assert_eq!(w.years, l.years);
        assert_eq!(format!("{:?}", w.values), format!("{:?}", l.values));
        let dup = write(
            &dir,
            "d.csv",
            "country_code,name,include_code,year,e0\n1,A,2,1950,40\n1,A,2,1950,41\n",
        );
        assert!(read_long(&dup).unwrap_err().to_string().contains("twice"));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn include_code_three_follows_bayeslife() {
        let t = E0Table {
            codes: vec![1, 2, 3],
            names: vec!["a".into(), "b".into(), "c".into()],
            include_codes: vec![2, 3, 1],
            last_observed: vec![None; 3],
            years: vec![1950],
            values: vec![vec![1.0]; 3],
        };
        let (left, hiv) = resolve_include_codes(&t, false);
        assert_eq!(left.include_codes, [2, 0, 1]);
        assert_eq!(hiv, [2]);
        let (inc, _) = resolve_include_codes(&t, true);
        assert_eq!(inc.include_codes, [2, 2, 1]);
    }
}
