//! lifex-io: reading e0 files in bayesLife's `my.e0.file` layout and per-country bounds in
//! `country.overwrites`'s, reading the starting values of R bayesLife's stored chains, and
//! writing lifex's chains as CSV.

use lifex_core::data::E0Table;
use lifex_core::mcmc::{COUNTRY_NAMES, Draws, State, WORLD_NAMES, World};
use lifex_core::options::CountryOverwrite;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use thiserror::Error;

mod mortcast;
pub use mortcast::*;

#[derive(Debug, Error)]
pub enum IoError {
    #[error("{path}: {source}")]
    File {
        path: PathBuf,
        source: std::io::Error,
    },
    #[error("{path}: {source}")]
    Csv { path: PathBuf, source: csv::Error },
    #[error("{path}: {msg}")]
    Format { path: PathBuf, msg: String },
}

fn format_err(path: &Path, msg: impl Into<String>) -> IoError {
    IoError::Format {
        path: path.to_path_buf(),
        msg: msg.into(),
    }
}

fn csv_err(path: &Path) -> impl Fn(csv::Error) -> IoError + '_ {
    move |source| IoError::Csv {
        path: path.to_path_buf(),
        source,
    }
}

fn file_err(path: &Path) -> impl Fn(std::io::Error) -> IoError + '_ {
    move |source| IoError::File {
        path: path.to_path_buf(),
        source,
    }
}

/// Parses a number as R writes it: `NA` and an empty field are missing (NaN).
pub fn parse_r_number(s: &str) -> Result<f64, String> {
    let t = s.trim();
    match t {
        "" | "NA" | "NaN" => Ok(f64::NAN),
        "Inf" => Ok(f64::INFINITY),
        "-Inf" => Ok(f64::NEG_INFINITY),
        _ => t.parse::<f64>().map_err(|e| format!("'{t}': {e}")),
    }
}

/// Reads an e0 file in bayesLife's `my.e0.file` layout: comma-separated (`.csv`) or
/// tab-separated (otherwise), with columns `country_code`, `name` (or `country`),
/// `include_code`, optionally `last.observed`, and one column per year (four-digit names, as
/// bayesTFR selects them).  Other columns are ignored.
pub fn read_e0_table(path: &Path) -> Result<E0Table, IoError> {
    let delim = if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("csv"))
    {
        b','
    } else {
        b'\t'
    };
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delim)
        .from_path(path)
        .map_err(csv_err(path))?;
    let headers = rdr.headers().map_err(csv_err(path))?.clone();
    let find = |name: &str| headers.iter().position(|h| h == name);
    let i_code = find("country_code").ok_or_else(|| format_err(path, "no country_code column"))?;
    let i_name = find("name").or_else(|| find("country"));
    let i_incl = find("include_code").ok_or_else(|| {
        format_err(
            path,
            "no include_code column (lifex does not read WPP's include table)",
        )
    })?;
    let i_last = find("last.observed");
    let year_cols: Vec<(usize, i32)> = headers
        .iter()
        .enumerate()
        .filter(|(_, h)| h.len() == 4 && h.bytes().all(|b| b.is_ascii_digit()))
        .map(|(i, h)| (i, h.parse().expect("four digits")))
        .collect();
    let mut t = E0Table {
        years: year_cols.iter().map(|&(_, y)| y).collect(),
        ..Default::default()
    };
    for (line, rec) in rdr.records().enumerate() {
        let rec = rec.map_err(csv_err(path))?;
        let row = line + 2;
        let num = |i: usize| -> Result<f64, IoError> {
            parse_r_number(rec.get(i).unwrap_or(""))
                .map_err(|e| format_err(path, format!("row {row}: {e}")))
        };
        let code = num(i_code)?;
        if !(code.is_finite() && code.fract() == 0.0) {
            return Err(format_err(path, format!("row {row}: bad country_code")));
        }
        let incl = num(i_incl)?;
        if !(incl.is_finite() && incl.fract() == 0.0) {
            return Err(format_err(path, format!("row {row}: bad include_code")));
        }
        t.codes.push(code as i64);
        t.names
            .push(i_name.and_then(|i| rec.get(i)).unwrap_or("").to_string());
        t.include_codes.push(incl as i32);
        t.last_observed.push(match i_last {
            Some(i) => {
                let v = num(i)?;
                if v.is_nan() { None } else { Some(v) }
            }
            None => None,
        });
        let mut vals = Vec::with_capacity(year_cols.len());
        for &(i, _) in &year_cols {
            vals.push(num(i)?);
        }
        t.values.push(vals);
    }
    Ok(t)
}

/// Reads per-country bounds in the layout of bayesLife's `country.overwrites`: a column
/// `country_code` and columns named as bayesLife names the bounds (`Triangle_1.c.prior.low` to
/// `Triangle_4.c.prior.up`, `k.c.prior.low`, `k.c.prior.up`, `z.c.prior.low`, `z.c.prior.up`),
/// one row per country (the rows apply in order); `NA` or an empty field leaves a bound as it is.
/// Comma-separated for `.csv`, tab-separated otherwise.
pub fn read_country_overwrites(path: &Path) -> Result<Vec<CountryOverwrite>, IoError> {
    let delim = if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("csv"))
    {
        b','
    } else {
        b'\t'
    };
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delim)
        .from_path(path)
        .map_err(csv_err(path))?;
    let headers = rdr.headers().map_err(csv_err(path))?.clone();
    let i_code = headers
        .iter()
        .position(|h| h == "country_code")
        .ok_or_else(|| format_err(path, "no country_code column"))?;
    let mut rows = Vec::new();
    for (line, rec) in rdr.records().enumerate() {
        let rec = rec.map_err(csv_err(path))?;
        let row = line + 2;
        let mut values = Vec::with_capacity(headers.len());
        for (i, h) in headers.iter().enumerate() {
            let v = parse_r_number(rec.get(i).unwrap_or(""))
                .map_err(|e| format_err(path, format!("row {row}, {h}: {e}")))?;
            values.push((h, v));
        }
        let code = values[i_code].1;
        if !(code.is_finite() && code.fract() == 0.0) {
            return Err(format_err(path, format!("row {row}: bad country_code")));
        }
        let ow = CountryOverwrite::from_r_columns(code as i64, values)
            .map_err(|e| format_err(path, e.to_string()))?;
        rows.push(ow);
    }
    Ok(rows)
}

/// Reads the first row of one of bayesLife's chain files (`<par>.txt`, tab-separated).
fn first_row(path: &Path) -> Result<Vec<f64>, IoError> {
    let f = File::open(path).map_err(file_err(path))?;
    let mut line = String::new();
    BufReader::new(f)
        .read_line(&mut line)
        .map_err(file_err(path))?;
    line.split_whitespace()
        .map(|s| parse_r_number(s).map_err(|e| format_err(path, e)))
        .collect()
}

/// The starting state of an R bayesLife chain: the first stored draw in its folder (`mc1`, ...),
/// for the countries `codes` in the run's order.
pub fn read_r_chain_start(dir: &Path, codes: &[i64]) -> Result<State, IoError> {
    let get = |name: &str, n: usize| -> Result<Vec<f64>, IoError> {
        let p = dir.join(name);
        let v = first_row(&p)?;
        if v.len() != n {
            return Err(format_err(
                &p,
                format!("expected {n} values, found {}", v.len()),
            ));
        }
        Ok(v)
    };
    let tri = get("Triangle.txt", 4)?;
    let lam = get("lambda.txt", 4)?;
    let world = World {
        triangle: [tri[0], tri[1], tri[2], tri[3]],
        k: get("k.txt", 1)?[0],
        z: get("z.txt", 1)?[0],
        lambda: [lam[0], lam[1], lam[2], lam[3]],
        lambda_k: get("lambda.k.txt", 1)?[0],
        lambda_z: get("lambda.z.txt", 1)?[0],
        omega: get("omega.txt", 1)?[0],
    };
    let mut countries = Vec::with_capacity(codes.len());
    for code in codes {
        let t = get(&format!("Triangle.c_country{code}.txt"), 4)?;
        let k = get(&format!("k.c_country{code}.txt"), 1)?[0];
        let z = get(&format!("z.c_country{code}.txt"), 1)?[0];
        countries.push([t[0], t[1], t[2], t[3], k, z]);
    }
    Ok(State { world, countries })
}

/// An R chain's draws: the world parameters of each draw, and each country's parameters by draw.
pub type RChain = (Vec<[f64; 13]>, Vec<Vec<[f64; 6]>>);

/// Every stored draw of an R bayesLife chain folder (`mc1`, ...): the world parameters in the
/// order of `WORLD_NAMES` and each country's parameters, for the countries `codes`.  R writes 15
/// significant digits.
pub fn read_r_chain(dir: &Path, codes: &[i64]) -> Result<RChain, IoError> {
    let rows = |name: &str, n: usize| -> Result<Vec<Vec<f64>>, IoError> {
        let p = dir.join(name);
        let text = std::fs::read_to_string(&p).map_err(file_err(&p))?;
        text.lines()
            .map(|l| {
                let v: Result<Vec<f64>, IoError> = l
                    .split_whitespace()
                    .map(|x| parse_r_number(x).map_err(|e| format_err(&p, e)))
                    .collect();
                let v = v?;
                if v.len() != n {
                    return Err(format_err(&p, format!("expected {n} values per row")));
                }
                Ok(v)
            })
            .collect()
    };
    let tri = rows("Triangle.txt", 4)?;
    let lam = rows("lambda.txt", 4)?;
    let one = |name: &str| -> Result<Vec<f64>, IoError> {
        Ok(rows(name, 1)?.into_iter().map(|v| v[0]).collect())
    };
    let (k, z, lk, lz, om) = (
        one("k.txt")?,
        one("z.txt")?,
        one("lambda.k.txt")?,
        one("lambda.z.txt")?,
        one("omega.txt")?,
    );
    let n = tri.len();
    let world: Vec<[f64; 13]> = (0..n)
        .map(|d| {
            [
                tri[d][0], tri[d][1], tri[d][2], tri[d][3], k[d], z[d], lam[d][0], lam[d][1],
                lam[d][2], lam[d][3], lk[d], lz[d], om[d],
            ]
        })
        .collect();
    let mut countries = Vec::with_capacity(codes.len());
    for code in codes {
        let t = rows(&format!("Triangle.c_country{code}.txt"), 4)?;
        let kc = one(&format!("k.c_country{code}.txt"))?;
        let zc = one(&format!("z.c_country{code}.txt"))?;
        countries.push(
            (0..t.len())
                .map(|d| [t[d][0], t[d][1], t[d][2], t[d][3], kc[d], zc[d]])
                .collect(),
        );
    }
    Ok((world, countries))
}

/// Writes chains as two CSV files: `world.csv` (chain, iter and the world parameters) and
/// `countries.csv` (chain, iter, country_code and the country parameters).  Numbers are written
/// in Rust's shortest form that reads back into the same double.
pub fn write_draws(dir: &Path, chains: &[&Draws], codes: &[i64]) -> Result<(), IoError> {
    std::fs::create_dir_all(dir).map_err(file_err(dir))?;
    let wp = dir.join("world.csv");
    let cp = dir.join("countries.csv");
    let mut w = BufWriter::new(File::create(&wp).map_err(file_err(&wp))?);
    let mut c = BufWriter::new(File::create(&cp).map_err(file_err(&cp))?);
    writeln!(w, "chain,iter,{}", WORLD_NAMES.join(",")).map_err(file_err(&wp))?;
    writeln!(c, "chain,iter,country_code,{}", COUNTRY_NAMES.join(",")).map_err(file_err(&cp))?;
    for (ch, d) in chains.iter().enumerate() {
        for (k, iter) in d.iters.iter().enumerate() {
            let vals: Vec<String> = d.world[k].iter().map(|v| format!("{v:e}")).collect();
            writeln!(w, "{},{},{}", ch + 1, iter, vals.join(",")).map_err(file_err(&wp))?;
            for (j, code) in codes.iter().enumerate() {
                let p = &d.countries[k * d.n_countries + j];
                let vals: Vec<String> = p.iter().map(|v| format!("{v:e}")).collect();
                writeln!(c, "{},{},{},{}", ch + 1, iter, code, vals.join(","))
                    .map_err(file_err(&cp))?;
            }
        }
    }
    w.flush().map_err(file_err(&wp))?;
    c.flush().map_err(file_err(&cp))?;
    Ok(())
}
