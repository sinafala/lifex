//! The files of MDMx's MortCast step (`R/mortcast_schedules.R`): its inputs `rates.csv` (pop, sex,
//! year, age, mx: each population's death rates over its fitting window) and `e0.csv` (pop, year,
//! female, male: the target e0), and its output `mx.csv` (pop, sex, year, age, mx).

use super::{IoError, csv_err, file_err, format_err, parse_r_number};
use lifex_core::mortcast::{Mortcast, RateMatrix};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// One population's inputs, as `R/mortcast_schedules.R` arranges them: the rates as ages x years
/// matrices (ages and years in increasing order, as `dcast(age ~ year)` makes them) and the
/// targets in the order of their years.
#[derive(Clone, Debug, PartialEq)]
pub struct MortcastPopulation {
    pub pop: String,
    /// The years of the rates (the matrices' columns).
    pub years: Vec<i32>,
    pub male: RateMatrix,
    pub female: RateMatrix,
    /// The years of the targets.
    pub e0_years: Vec<i32>,
    pub e0_female: Vec<f64>,
    pub e0_male: Vec<f64>,
}

fn columns(
    path: &Path,
    headers: &csv::StringRecord,
    names: &[&str],
) -> Result<Vec<usize>, IoError> {
    names
        .iter()
        .map(|n| {
            headers
                .iter()
                .position(|h| h == *n)
                .ok_or_else(|| format_err(path, format!("no column {n}")))
        })
        .collect()
}

fn int(path: &Path, s: &str, what: &str) -> Result<i32, IoError> {
    let v = parse_r_number(s).map_err(|e| format_err(path, e))?;
    if v.fract() != 0.0 || !v.is_finite() {
        return Err(format_err(
            path,
            format!("{what} '{s}' is not a whole number"),
        ));
    }
    Ok(v as i32)
}

/// Reads `rates.csv` and `e0.csv` from an MDMx MortCast work folder.  The populations come in the
/// order of their first row in `e0.csv`.
///
/// Refused, with a message naming the population and the cell: a population of `e0.csv` with no
/// rates; a rate that is missing (an age and year absent, `NA`) or not positive (R's script stops
/// with "rates missing or not positive", and MortCast itself would stop with "missing value
/// where TRUE/FALSE needed", MortCast issue #9); a cell given twice; sexes with different ages
/// or years.
pub fn read_mortcast_folder(dir: &Path) -> Result<Vec<MortcastPopulation>, IoError> {
    // e0.csv
    let path = dir.join("e0.csv");
    let mut rdr = csv::Reader::from_path(&path).map_err(csv_err(&path))?;
    let h = rdr.headers().map_err(csv_err(&path))?.clone();
    let c = columns(&path, &h, &["pop", "year", "female", "male"])?;
    let mut order: Vec<String> = Vec::new();
    let mut targets: HashMap<String, Vec<(i32, f64, f64)>> = HashMap::new();
    for rec in rdr.records() {
        let rec = rec.map_err(csv_err(&path))?;
        let pop = rec[c[0]].to_string();
        let year = int(&path, &rec[c[1]], "year")?;
        let f = parse_r_number(&rec[c[2]]).map_err(|e| format_err(&path, e))?;
        let m = parse_r_number(&rec[c[3]]).map_err(|e| format_err(&path, e))?;
        if !targets.contains_key(&pop) {
            order.push(pop.clone());
        }
        targets.entry(pop).or_default().push((year, f, m));
    }
    // rates.csv
    let path = dir.join("rates.csv");
    let mut rdr = csv::Reader::from_path(&path).map_err(csv_err(&path))?;
    let h = rdr.headers().map_err(csv_err(&path))?.clone();
    let c = columns(&path, &h, &["pop", "sex", "year", "age", "mx"])?;
    // pop -> sex -> (age, year) -> mx
    type Cells = BTreeMap<(i32, i32), f64>;
    let mut rates: HashMap<String, [Cells; 2]> = HashMap::new();
    for rec in rdr.records() {
        let rec = rec.map_err(csv_err(&path))?;
        let pop = &rec[c[0]];
        let s = match &rec[c[1]] {
            "male" => 0,
            "female" => 1,
            other => return Err(format_err(&path, format!("{pop}: unknown sex '{other}'"))),
        };
        let year = int(&path, &rec[c[2]], "year")?;
        let age = int(&path, &rec[c[3]], "age")?;
        let mx = parse_r_number(&rec[c[4]]).map_err(|e| format_err(&path, e))?;
        let cells = &mut rates.entry(pop.to_string()).or_default()[s];
        if cells.insert((age, year), mx).is_some() {
            return Err(format_err(
                &path,
                format!("{pop}, {}, age {age}, year {year}: given twice", &rec[c[1]]),
            ));
        }
    }
    let mut out = Vec::with_capacity(order.len());
    for pop in order {
        let r = rates
            .get(&pop)
            .ok_or_else(|| format_err(&path, format!("no rates for {pop}")))?;
        let mut mats: Vec<(Vec<i32>, Vec<i32>, RateMatrix)> = Vec::new();
        for (s, sex) in [(0, "male"), (1, "female")] {
            let cells = &r[s];
            if cells.is_empty() {
                return Err(format_err(&path, format!("no {sex} rates for {pop}")));
            }
            let ages: Vec<i32> = cells
                .keys()
                .map(|k| k.0)
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let years: Vec<i32> = cells
                .keys()
                .map(|k| k.1)
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let mut values = Vec::with_capacity(ages.len() * years.len());
            for &y in &years {
                for &a in &ages {
                    let v = cells.get(&(a, y)).copied().unwrap_or(f64::NAN);
                    if v.is_nan() {
                        return Err(format_err(
                            &path,
                            format!(
                                "{pop}, {sex}, age {a}, year {y}: rate missing (MortCast issue #9)"
                            ),
                        ));
                    }
                    if v <= 0.0 || !v.is_finite() {
                        return Err(format_err(
                            &path,
                            format!(
                                "{pop}, {sex}, age {a}, year {y}: rate {v} is not a finite positive number \
                                 (MortCast issue #9)"
                            ),
                        ));
                    }
                    values.push(v);
                }
            }
            mats.push((ages.clone(), years, RateMatrix { ages, values }));
        }
        let (fa, fy, female) = mats.pop().unwrap();
        let (ma, my, male) = mats.pop().unwrap();
        if my != fy {
            return Err(format_err(
                &path,
                format!("{pop}: the sexes' rates cover different years"),
            ));
        }
        if ma != fa {
            return Err(format_err(
                &path,
                format!("{pop}: the sexes' rates have different ages"),
            ));
        }
        let mut t = targets.remove(&pop).unwrap();
        t.sort_by_key(|x| x.0); // order(year), stable
        out.push(MortcastPopulation {
            pop,
            years: fy,
            male,
            female,
            e0_years: t.iter().map(|x| x.0).collect(),
            e0_female: t.iter().map(|x| x.1).collect(),
            e0_male: t.iter().map(|x| x.2).collect(),
        });
    }
    Ok(out)
}

/// Writes `mx.csv` as `R/mortcast_schedules.R` does: for each population, the female rates and
/// then the male ones, year by year, age by age.  Numbers in Rust's shortest form that reads back
/// into the same double.
pub fn write_mortcast_mx(
    path: &Path,
    pops: &[(&MortcastPopulation, &Mortcast)],
) -> Result<(), IoError> {
    let mut w = BufWriter::new(File::create(path).map_err(file_err(path))?);
    writeln!(w, "pop,sex,year,age,mx").map_err(file_err(path))?;
    for (p, r) in pops {
        let na = r.ages.len();
        for (sex, f) in [("female", &r.female), ("male", &r.male)] {
            for (t, year) in p.e0_years.iter().enumerate() {
                for (x, age) in r.ages.iter().enumerate() {
                    writeln!(w, "{},{sex},{year},{age},{:e}", p.pop, f.mx[t * na + x])
                        .map_err(file_err(path))?;
                }
            }
        }
    }
    w.flush().map_err(file_err(path))
}

/// Writes the targets that were not met (MortCast issue #7): pop, sex, year, target, reached
/// (the schedule's e0 in MortCast's life table), shortfall (target - reached).
pub fn write_mortcast_shortfall(
    path: &Path,
    pops: &[(&MortcastPopulation, &Mortcast)],
) -> Result<(), IoError> {
    let mut w = BufWriter::new(File::create(path).map_err(file_err(path))?);
    writeln!(w, "pop,sex,year,target,reached,shortfall").map_err(file_err(path))?;
    for (p, r) in pops {
        for s in r.shortfall.iter().flatten() {
            writeln!(
                w,
                "{},{},{},{:e},{:e},{:e}",
                p.pop,
                s.sex.name(),
                p.e0_years[s.period],
                s.target,
                s.reached,
                s.target - s.reached
            )
            .map_err(file_err(path))?;
        }
    }
    w.flush().map_err(file_err(path))
}
