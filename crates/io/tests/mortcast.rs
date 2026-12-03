//! MDMx's MortCast work folder: `rates.csv` and `e0.csv` read as `R/mortcast_schedules.R` reads
//! them, and `mx.csv` written in its layout; the schedules equal MortCast's (the fixtures of
//! `fixtures/make_fixtures_mortcast.R`).

use lifex_core::mortcast::{AxIndex, MortcastOptions, lileecarter_estimate, mortcast};
use lifex_io::{parse_r_number, read_mortcast_folder, write_mortcast_mx};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../fixtures")
        .join(name)
}

fn rows(name: &str) -> (csv::StringRecord, Vec<csv::StringRecord>) {
    let mut rdr = csv::Reader::from_path(fixture(name)).unwrap();
    let h = rdr.headers().unwrap().clone();
    (h, rdr.records().map(|r| r.unwrap()).collect())
}

fn col(h: &csv::StringRecord, n: &str) -> usize {
    h.iter().position(|x| x == n).unwrap()
}

/// A work folder with two populations: the fixture's cases `synth` (pop A) and `issue7` (pop B),
/// the rates' periods as years from 1990 and the targets' from 2021.  `skip` leaves out one rate
/// row and `zero` sets one to zero.
fn make_folder(dir: &Path, skip: Option<usize>, zero: Option<usize>) {
    std::fs::create_dir_all(dir).unwrap();
    let (h, r) = rows("mortcast_inputs.csv");
    let mut s = String::from("pop,sex,year,age,mx\n");
    let mut n = 0;
    for rec in &r {
        let pop = match &rec[col(&h, "case")] {
            "synth" => "A",
            "issue7" => "B",
            _ => continue,
        };
        n += 1;
        if Some(n) == skip {
            continue;
        }
        let year = 1990 + rec[col(&h, "period")].parse::<i32>().unwrap();
        let mx = if Some(n) == zero {
            "0"
        } else {
            &rec[col(&h, "mx")]
        };
        writeln!(
            s,
            "{pop},{},{year},{},{mx}",
            &rec[col(&h, "sex")],
            &rec[col(&h, "age")]
        )
        .unwrap();
    }
    std::fs::write(dir.join("rates.csv"), s).unwrap();
    let (h, r) = rows("mortcast_targets.csv");
    let mut s = String::from("pop,year,female,male\n");
    // B first: the populations come in the order of e0.csv
    for (case, pop) in [("p_issue7", "B"), ("p_synth_rot", "A")] {
        for rec in r.iter().filter(|x| &x[col(&h, "case")] == case) {
            let year = 2021 + rec[col(&h, "period")].parse::<i32>().unwrap();
            writeln!(
                s,
                "{pop},{year},{},{}",
                &rec[col(&h, "e0f")],
                &rec[col(&h, "e0m")]
            )
            .unwrap();
        }
    }
    std::fs::write(dir.join("e0.csv"), s).unwrap();
}

fn temp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("lifex-mortcast-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

#[test]
fn work_folder_round_trip_matches_r() {
    let dir = temp("ok");
    make_folder(&dir, None, None);
    let pops = read_mortcast_folder(&dir).unwrap();
    assert_eq!(pops.len(), 2);
    assert_eq!(pops[0].pop, "B");
    assert_eq!(pops[0].years.len(), 30);
    assert_eq!(pops[0].female.ages, (0..=100).collect::<Vec<_>>());
    let res: Vec<_> = pops
        .iter()
        .map(|p| {
            let lc = lileecarter_estimate(&p.male, &p.female, &AxIndex::Last).unwrap();
            mortcast(
                &p.e0_male,
                &p.e0_female,
                &lc,
                &MortcastOptions::mortcast_defaults(),
            )
            .unwrap()
        })
        .collect();
    let pairs: Vec<_> = pops.iter().zip(&res).collect();
    write_mortcast_mx(&dir.join("mx.csv"), &pairs).unwrap();
    // mx.csv against R's mortcast(), cell by cell
    let (h, r) = rows("mortcast_pred.csv");
    let mut rdr = csv::Reader::from_path(dir.join("mx.csv")).unwrap();
    let got: Vec<csv::StringRecord> = rdr.records().map(|x| x.unwrap()).collect();
    let mut k = 0;
    let mut identical = 0;
    for (case, pop) in [("p_issue7", "B"), ("p_synth_rot", "A")] {
        for sex in ["female", "male"] {
            for rec in r
                .iter()
                .filter(|x| &x[col(&h, "case")] == case && &x[col(&h, "sex")] == sex)
            {
                let g = &got[k];
                assert_eq!((&g[0], &g[1]), (pop, sex));
                assert_eq!(
                    g[2].parse::<i32>().unwrap(),
                    2021 + rec[col(&h, "period")].parse::<i32>().unwrap()
                );
                assert_eq!(&g[3], &rec[col(&h, "row")]);
                let (a, b) = (
                    parse_r_number(&g[4]).unwrap(),
                    parse_r_number(&rec[col(&h, "mx")]).unwrap(),
                );
                let tol = if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
                    0.0
                } else {
                    1e-12
                };
                assert!((a - b).abs() <= tol * b.abs(), "row {k}: {a} vs {b}");
                identical += usize::from(a.to_bits() == b.to_bits());
                k += 1;
            }
        }
    }
    assert_eq!(k, got.len());
    eprintln!("mx.csv: {k} rates, {identical} bit-identical to R's");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_and_zero_rates_are_named() {
    let dir = temp("missing");
    make_folder(&dir, Some(5), None);
    let e = read_mortcast_folder(&dir).unwrap_err().to_string();
    assert!(e.contains("A, male, age 4, year 1990: rate missing"), "{e}");
    let dir2 = temp("zero");
    make_folder(&dir2, None, Some(5));
    let e = read_mortcast_folder(&dir2).unwrap_err().to_string();
    assert!(
        e.contains("A, male, age 4, year 1990: rate 0 is not a finite positive number"),
        "{e}"
    );
    let _ = std::fs::remove_dir_all(&dir);
    let _ = std::fs::remove_dir_all(&dir2);
}
