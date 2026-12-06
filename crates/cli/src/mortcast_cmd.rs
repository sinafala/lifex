//! `lifex mortcast DIR`: MortCast 2.8-0's coherent rotated Lee-Carter schedules for a work folder
//! in MDMx's layout: `lileecarter.estimate(mxM, mxF, nx = 1, ax.index)`, then
//! `mortcast(e0m, e0f, lc, rotate)` with MortCast's other defaults.  By default a_x is MortCast's
//! own (the mean over every year); `--profile mdmx` (or `--fix mortcast_ax=last`) takes it from
//! the last year, as MDMx's `R/mortcast_schedules.R` does (`ax.index = ncol(mx)`).
//!
//! Reads `rates.csv` and `e0.csv` (and `settings.json`'s `rotate` unless `--rotate` is given);
//! writes `mx.csv`, `failures.csv` and `warnings.csv` (a `message` column, as the R script
//! writes them), and with `--unreachable report` also `shortfall.csv`.  A population that fails
//! stops the run, as in the R script: its message goes to `failures.csv` and the exit status is 1.

use clap::{Args, ValueEnum};
use lifex_core::lifetable::A0Rule;
use lifex_core::mortcast::{
    AxIndex, Mortcast, MortcastOptions, UnreachableTarget, lileecarter_estimate, mortcast,
};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

#[derive(Clone, Copy, ValueEnum)]
pub enum AxIndexArg {
    /// a_x from the last year of the rates (MDMx's script)
    Last,
    /// a_x the mean over every year (MortCast's default; MortCast issue #6)
    Mean,
}

#[derive(Clone, Copy, ValueEnum)]
pub enum UnreachableArg {
    /// MortCast: the schedule at the bound of k, silently (MortCast issue #7)
    Ceiling,
    /// The same schedules, and shortfall.csv with every target not met
    Report,
    /// Stop with an error
    Error,
}

#[derive(Clone, Copy, ValueEnum)]
pub enum A0Arg {
    /// Andreev-Kingkade (MortCast's default)
    Ak,
    /// Coale-Demeny
    Cd,
}

#[derive(Args)]
pub struct MortcastArgs {
    /// The work folder: rates.csv (pop, sex, year, age, mx) and e0.csv (pop, year, female, male).
    pub dir: PathBuf,
    /// Rotate b_x (default: settings.json's "rotate" if the folder has one, else true, MortCast's
    /// default).
    #[arg(long)]
    pub rotate: Option<bool>,
    /// a_x (default: MortCast's mean, or the fixes' choice).
    #[arg(long, value_enum)]
    pub ax_index: Option<AxIndexArg>,
    /// A target e0 the schedule cannot reach (default: MortCast's ceiling, or the fixes' choice).
    #[arg(long, value_enum)]
    pub unreachable: Option<UnreachableArg>,
    /// The rule for a_0 in MortCast's life table.
    #[arg(long, value_enum, default_value_t = A0Arg::Ak)]
    pub a0rule: A0Arg,
    /// Male rates at least the female ones at every age (MortCast's constrain.all.ages).
    #[arg(long)]
    pub constrain_all_ages: bool,
    /// Where to write (default: the work folder).
    #[arg(long)]
    pub out: Option<PathBuf>,
    /// A set of fixes (mdmx: a_x from the last year).
    #[arg(long)]
    pub profile: Option<String>,
    /// A fix, NAME[=VALUE]; repeatable: mortcast_ax, mortcast_unreachable.
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    pub fixes: Vec<String>,
}

/// settings.json's "rotate", read as R's `isTRUE(cfg$rotate)`.
fn settings_rotate(dir: &Path) -> Res<Option<bool>> {
    let p = dir.join("settings.json");
    if !p.exists() {
        return Ok(None);
    }
    let v: serde_json::Value = serde_json::from_str(&fs::read_to_string(&p)?)
        .map_err(|e| format!("{}: {e}", p.display()))?;
    Ok(Some(matches!(
        v.get("rotate"),
        Some(serde_json::Value::Bool(true))
    )))
}

fn write_messages(path: &Path, messages: &[String]) -> Res<()> {
    let mut f = fs::File::create(path)?;
    writeln!(f, "message")?;
    for m in messages {
        writeln!(f, "\"{}\"", m.replace('"', "\"\""))?;
    }
    Ok(())
}

pub fn run(a: MortcastArgs) -> Res<()> {
    crate::fixes::check_for("mortcast", &a.fixes)?;
    let out = a.out.clone().unwrap_or_else(|| a.dir.clone());
    fs::create_dir_all(&out)?;
    let rotate = match a.rotate {
        Some(r) => r,
        None => settings_rotate(&a.dir)?.unwrap_or(true),
    };
    let mut fixes = match &a.profile {
        Some(p) => crate::fixes::Fixes::profile(p)?,
        None => crate::fixes::Fixes::default(),
    };
    for f in &a.fixes {
        fixes.set_arg(f)?;
    }
    let opts = MortcastOptions {
        rotate,
        a0rule: match a.a0rule {
            A0Arg::Ak => A0Rule::AndreevKingkade,
            A0Arg::Cd => A0Rule::CoaleDemeny,
        },
        constrain_all_ages: a.constrain_all_ages,
        unreachable: match a.unreachable {
            Some(UnreachableArg::Ceiling) => UnreachableTarget::Ceiling,
            Some(UnreachableArg::Report) => UnreachableTarget::Report,
            Some(UnreachableArg::Error) => UnreachableTarget::Error,
            None => fixes.unreachable(),
        },
        ..Default::default()
    };
    let ax_index = match a.ax_index {
        Some(AxIndexArg::Last) => AxIndex::Last,
        Some(AxIndexArg::Mean) => AxIndex::All,
        None => fixes.ax_index(),
    };
    let t0 = std::time::Instant::now();
    let result: Res<(Vec<lifex_io::MortcastPopulation>, Vec<Mortcast>)> = (|| {
        let pops = lifex_io::read_mortcast_folder(&a.dir)?;
        let mut res = Vec::with_capacity(pops.len());
        for p in &pops {
            let lc = lileecarter_estimate(&p.male, &p.female, &ax_index)
                .map_err(|e| format!("{}: lileecarter.estimate failed: {e}", p.pop))?;
            let r = mortcast(&p.e0_male, &p.e0_female, &lc, &opts)
                .map_err(|e| format!("{}: mortcast failed: {e}", p.pop))?;
            res.push(r);
        }
        Ok((pops, res))
    })();
    let (pops, res) = match result {
        Ok(x) => x,
        Err(e) => {
            write_messages(&out.join("failures.csv"), &[e.to_string()])?;
            write_messages(&out.join("warnings.csv"), &[])?;
            return Err(e);
        }
    };
    let pairs: Vec<_> = pops.iter().zip(&res).collect();
    lifex_io::write_mortcast_mx(&out.join("mx.csv"), &pairs)?;
    if opts.unreachable == UnreachableTarget::Report {
        lifex_io::write_mortcast_shortfall(&out.join("shortfall.csv"), &pairs)?;
    }
    write_messages(&out.join("failures.csv"), &[])?;
    write_messages(&out.join("warnings.csv"), &[])?;
    let unmet: usize = res
        .iter()
        .map(|r| {
            [&r.female, &r.male]
                .iter()
                .map(|f| {
                    f.status
                        .iter()
                        .filter(|s| **s != lifex_core::mortcast::TargetStatus::Met)
                        .count()
                })
                .sum::<usize>()
        })
        .sum();
    eprintln!(
        "{} populations, {} targets per sex at most, {unmet} targets not met; {:.3} s",
        pops.len(),
        pops.iter().map(|p| p.e0_years.len()).max().unwrap_or(0),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

/// MDMx's first call of `R/mortcast_schedules.R` after a bayesLife run
/// (`mdmx.bayeslife.schedules`): the targets are the forecast's median female and male e0 in the
/// years after the origin, for every population of the forecast, named by `codes.csv`
/// (`pop,country_code`) and in sorted order, as MDMx's pivot table orders them; the rates are
/// MDMx's `rates.csv` for the run.  Writes the work folder `<out>/mortcast` (`rates.csv`, `e0.csv`,
/// `settings.json`) and MortCast's `mx.csv` there, with MDMx's settings (rotation, a_x from the
/// last year).  MDMx's later calls, which move the targets until the schedules' e0 in MDMx's own
/// life table is the median, stay in MDMx.
pub fn schedules_after_forecast(
    rows: &[lifex_core::forecast::ForecastRow],
    origin: i32,
    codes: &Path,
    rates: &Path,
    out: &Path,
) -> Res<()> {
    use std::collections::BTreeMap;
    let mut names: BTreeMap<i64, String> = BTreeMap::new();
    let mut rdr = csv::Reader::from_path(codes).map_err(|e| format!("{}: {e}", codes.display()))?;
    let h = rdr.headers()?.clone();
    let ip = h
        .iter()
        .position(|x| x == "pop")
        .ok_or("codes.csv: no column pop")?;
    let ic = h
        .iter()
        .position(|x| x == "country_code")
        .ok_or("codes.csv: no column country_code")?;
    for r in rdr.records() {
        let r = r?;
        let code = lifex_io::parse_r_number(&r[ic])? as i64;
        names.insert(code, r[ip].to_string());
    }
    // (pop, year) -> [female, male]
    let mut targets: BTreeMap<(String, i32), [f64; 2]> = BTreeMap::new();
    for r in rows {
        if r.year <= origin {
            continue;
        }
        let j = match r.sex {
            "female" => 0,
            "male" => 1,
            _ => continue,
        };
        let pop = names
            .get(&r.code)
            .ok_or_else(|| format!("population {} is not in {}", r.code, codes.display()))?;
        targets
            .entry((pop.clone(), r.year))
            .or_insert([f64::NAN; 2])[j] = r.q[0];
    }
    let dir = out.join("mortcast");
    fs::create_dir_all(&dir)?;
    fs::copy(rates, dir.join("rates.csv"))?;
    let mut f = fs::File::create(dir.join("e0.csv"))?;
    writeln!(f, "pop,year,female,male")?;
    for ((pop, year), [fe, ma]) in &targets {
        writeln!(f, "{pop},{year},{fe:e},{ma:e}")?;
    }
    fs::write(dir.join("settings.json"), "{\"rotate\": true}\n")?;
    run(MortcastArgs {
        dir: dir.clone(),
        rotate: Some(true),
        ax_index: Some(AxIndexArg::Last),
        unreachable: Some(UnreachableArg::Ceiling),
        a0rule: A0Arg::Ak,
        constrain_all_ages: false,
        out: None,
        profile: None,
        fixes: Vec::new(),
    })
}
