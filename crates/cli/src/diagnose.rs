//! `lifex diagnose`: bayesLife's `e0.diagnose` (Raftery-Lewis through bayesTFR's `.do.diagnose`,
//! [`lifex_core::raftery::e0_diagnose`]) with coda's Gelman-Rubin R-hat and effective sizes beside
//! it, for every parameter of the run.

use crate::runfolder::{RunDir, now_utc, num};
use lifex_core::diagnostics::{effective_size_chains, gelman_psrf};
use lifex_core::mcmc::{COUNTRY_NAMES, Draws, WORLD_NAMES};
use lifex_core::projection::thinned_burnin;
use lifex_core::raftery::{DiagnoseError, E0Diagnosis, RafteryOptions, e0_diagnose};
use serde::Serialize;
use std::io::Write;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// `e0.diagnose(thin, burnin)` on the chains (`codes` are their populations).
pub fn raftery(
    chains: &[&Draws],
    codes: &[i64],
    burnin: u64,
    thin: u64,
    skip_constant: bool,
) -> Result<E0Diagnosis, DiagnoseError> {
    let opts = RafteryOptions {
        fix_bayestfr_15: skip_constant,
        ..Default::default()
    };
    e0_diagnose(chains, codes, burnin, thin, &opts)
}

/// `convergence.json`: e0.diagnose's verdict.
#[derive(Serialize)]
pub struct Verdict {
    pub time: String,
    pub burnin: u64,
    pub thin: u64,
    /// "green" (converged), "red" or "error"
    pub status: String,
    /// Iterations still needed (bayesTFR's `iter.needed`), when red.
    pub iter_needed: Option<f64>,
    /// The iterations after burn-in in all chains, and `floor(iter / thin)`, the number of
    /// trajectories bayesLife would use.
    pub iter_total: Option<u64>,
    pub use_nr_traj: Option<u64>,
    /// The parameters not converged: name, iterations needed in all, still to run.
    pub not_converged: Vec<(String, f64, f64)>,
    /// The parameters constant in a chain (with the fix raftery_skip_constant).
    pub constant: Vec<String>,
    pub error: Option<String>,
    /// MDMx's note for bayesTFR's known failures (bayesTFR #15).
    pub note: Option<String>,
}

impl Verdict {
    pub fn from(r: &Result<E0Diagnosis, DiagnoseError>, burnin: u64, thin: u64) -> Self {
        match r {
            Ok(d) => Verdict {
                time: now_utc(),
                burnin,
                thin,
                status: if d.green { "green" } else { "red" }.into(),
                iter_needed: Some(d.iter_needed),
                iter_total: Some(d.iter_total),
                use_nr_traj: Some(d.use_nr_traj),
                not_converged: d.not_converged.clone(),
                constant: d.constant.clone(),
                error: None,
                note: None,
            },
            Err(e) => Verdict {
                time: now_utc(),
                burnin,
                thin,
                status: "error".into(),
                iter_needed: None,
                iter_total: None,
                use_nr_traj: None,
                not_converged: Vec::new(),
                constant: Vec::new(),
                error: Some(e.to_string()),
                note: e.mdmx_note().map(str::to_string),
            },
        }
    }
}

/// Writes `diagnostics.csv` (one row per parameter: R-hat and effective size over the stored
/// draws after burn-in, and Raftery-Lewis's medians over the chains of the iterations needed and
/// of the burn-in for q = 0.025 and 0.975) and `convergence.json`.
#[allow(clippy::too_many_arguments)]
pub fn write(
    run: &RunDir,
    chains: &[&Draws],
    codes: &[i64],
    mc_thin: u64,
    burnin: u64,
    thin: u64,
    rl: &Result<E0Diagnosis, DiagnoseError>,
) -> Res<()> {
    let tb = thinned_burnin(mc_thin, burnin);
    let nc = codes.len();
    let rl_world: std::collections::HashMap<&str, ([f64; 2], [f64; 2])> = match rl {
        Ok(d) => d
            .world
            .iter()
            .chain(&d.countries)
            .map(|p| (p.name.as_str(), (p.n_median, p.burnin_median)))
            .collect(),
        Err(_) => Default::default(),
    };
    let mut f = std::io::BufWriter::new(std::fs::File::create(run.file("diagnostics.csv"))?);
    writeln!(
        f,
        "parameter,country_code,rhat,ess,rl_n_q025,rl_n_q975,rl_burnin_q025,rl_burnin_q975"
    )?;
    let series = |get: &dyn Fn(&Draws, usize) -> f64| -> Vec<Vec<f64>> {
        chains
            .iter()
            .map(|d| (tb.min(d.len())..d.len()).map(|k| get(d, k)).collect())
            .collect()
    };
    let mut row = |name: &str, code: Option<i64>, rl_name: String, s: Vec<Vec<f64>>| -> Res<()> {
        let refs: Vec<&[f64]> = s.iter().map(|v| v.as_slice()).collect();
        let (rhat, ess) = if refs.iter().all(|r| r.len() > 1) {
            (gelman_psrf(&refs), effective_size_chains(&refs))
        } else {
            (f64::NAN, f64::NAN)
        };
        let (n, b) = rl_world
            .get(rl_name.as_str())
            .copied()
            .unwrap_or(([f64::NAN; 2], [f64::NAN; 2]));
        writeln!(
            f,
            "{name},{},{},{},{},{},{},{}",
            code.map_or("NA".to_string(), |c| c.to_string()),
            num(rhat),
            num(ess),
            num(n[0]),
            num(n[1]),
            num(b[0]),
            num(b[1])
        )?;
        Ok(())
    };
    for (j, name) in WORLD_NAMES.iter().enumerate() {
        row(name, None, name.to_string(), series(&|d, k| d.world[k][j]))?;
    }
    for (c, code) in codes.iter().enumerate() {
        for (j, name) in COUNTRY_NAMES.iter().enumerate() {
            row(
                name,
                Some(*code),
                format!("{name}_c{code}"),
                series(&|d, k| d.countries[k * nc + c][j]),
            )?;
        }
    }
    f.flush()?;
    let v = Verdict::from(rl, burnin, thin);
    std::fs::write(
        run.file("convergence.json"),
        serde_json::to_string_pretty(&v)? + "\n",
    )?;
    Ok(())
}
