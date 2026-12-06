//! A run folder: what `lifex fit` creates and the later commands read and extend.
//!
//! ```text
//! run/
//!   manifest.json         lifex's build, every setting and fix, the seeds, the inputs' SHA-256,
//!                         each step with its time
//!   run.toml              the TOML file the run was made from, as given
//!   inputs/               copies of the input files (the run reads these, not the originals)
//!   populations.csv       the populations in the model's order, with their role
//!   prepared.csv          the data as bayesLife's preparation leaves them
//!   chains/<k>/world.csv, chains/<k>/countries.csv, chains/<k>/state.json
//!   convergence.csv       the convergence rule's checks
//!   diagnostics.csv       R-hat, effective sizes and Raftery-Lewis, by parameter
//!   convergence.json      e0.diagnose's verdict
//!   gap.csv               the gap model's estimates
//!   predictions/female/   quantiles.csv, mean_sd.csv, reconstructed.csv, trajectories.csv.gz
//!   predictions/male/     the same for male e0
//! ```
//!
//! Every number is written in Rust's shortest form that reads back into the same double, so
//! reading a file back gives the values lifex computed.  `docs/formats.md` describes each file.

use crate::config::Settings;
use crate::version::BuildInfo;
use lifex_core::dl::DlPars;
use lifex_core::mcmc::{COUNTRY_NAMES, ChainRunner, Draws, State, WORLD_NAMES, World};
use lifex_core::rng::Stream;
use lifex_core::samplers::Events;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// The version of the run folder's layout.
pub const LAYOUT_VERSION: u32 = 1;

/// One input file of a run.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct InputFile {
    /// Where it was read from.
    pub original: String,
    /// Its copy, relative to the run folder.
    pub file: String,
    pub sha256: String,
}

/// One command run on the folder.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Step {
    pub command: String,
    /// The time it started (UTC).
    pub started: String,
    pub seconds: f64,
    /// lifex's version and commit that ran it (a later command can be a later lifex).
    pub lifex: String,
    /// What it did, in a few lines.
    #[serde(default)]
    pub notes: Vec<String>,
    /// The settings particular to this step (seeds, burn-in, the fixes in force).
    #[serde(default)]
    pub details: BTreeMap<String, serde_json::Value>,
}

/// One extra step (`lifex extra`), as later commands need to rebuild its data.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ExtraStep {
    /// The input role of its e0 file (`inputs`).
    pub e0: String,
    pub format: crate::input::Format,
    /// The input role of its overwrites, if any.
    pub country_overwrites: Option<String>,
    pub burnin: u64,
    pub thin: u64,
    pub seed: u64,
    pub replaced: Vec<i64>,
    pub added: Vec<i64>,
}

/// `manifest.json`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Manifest {
    pub layout: u32,
    pub lifex: BuildInfo,
    pub created: String,
    pub settings: Settings,
    /// Input files by role (`female`, `male`, `country_overwrites`, `supplemental`, `extra1`...).
    pub inputs: BTreeMap<String, InputFile>,
    /// Each chain's iterations so far.
    pub chains: Vec<ChainInfo>,
    #[serde(default)]
    pub extra_steps: Vec<ExtraStep>,
    pub steps: Vec<Step>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ChainInfo {
    pub chain: usize,
    /// The last finished iteration (1 is the starting state).
    pub iter: u64,
    pub thin: u64,
    pub stored_draws: usize,
}

/// A run folder.
pub struct RunDir {
    pub path: PathBuf,
}

impl RunDir {
    /// Creates a run folder.  An existing non-empty folder is an error unless `replace` is set,
    /// and then only a lifex run folder (one with a `manifest.json`) is deleted: lifex never
    /// deletes a folder it did not make.
    pub fn create(path: &Path, replace: bool) -> Res<RunDir> {
        if path.exists() {
            let empty = fs::read_dir(path)?.next().is_none();
            if !empty {
                if !replace {
                    return Err(format!(
                        "{} exists and is not empty; give another folder, or --replace to \
                         replace a lifex run folder",
                        path.display()
                    )
                    .into());
                }
                if !path.join("manifest.json").exists() {
                    return Err(format!(
                        "{} is not a lifex run folder (it has no manifest.json); lifex will not \
                         delete it",
                        path.display()
                    )
                    .into());
                }
                fs::remove_dir_all(path)?;
            }
        }
        fs::create_dir_all(path.join("inputs"))?;
        fs::create_dir_all(path.join("chains"))?;
        Ok(RunDir {
            path: fs::canonicalize(path)?,
        })
    }

    /// Opens an existing run folder.
    pub fn open(path: &Path) -> Res<(RunDir, Manifest)> {
        let m = path.join("manifest.json");
        let text = fs::read_to_string(&m).map_err(|e| {
            format!(
                "{}: {e} (is {} a lifex run folder?)",
                m.display(),
                path.display()
            )
        })?;
        let manifest: Manifest =
            serde_json::from_str(&text).map_err(|e| format!("{}: {e}", m.display()))?;
        if manifest.layout != LAYOUT_VERSION {
            return Err(format!(
                "{}: run folder layout {} (this lifex reads layout {LAYOUT_VERSION})",
                path.display(),
                manifest.layout
            )
            .into());
        }
        Ok((
            RunDir {
                path: fs::canonicalize(path)?,
            },
            manifest,
        ))
    }

    pub fn file(&self, rel: &str) -> PathBuf {
        self.path.join(rel)
    }

    pub fn chain_dir(&self, chain: usize) -> PathBuf {
        self.path.join("chains").join((chain + 1).to_string())
    }

    /// Writes the manifest (to a temporary file first, so that an interruption leaves the old one).
    pub fn save(&self, m: &Manifest) -> Res<()> {
        let tmp = self.path.join("manifest.json.tmp");
        fs::write(&tmp, serde_json::to_string_pretty(m)? + "\n")?;
        fs::rename(&tmp, self.path.join("manifest.json"))?;
        Ok(())
    }

    /// Copies an input file into `inputs/` under its role and records its SHA-256.
    pub fn copy_input(&self, role: &str, src: &Path) -> Res<InputFile> {
        let ext = src
            .extension()
            .map(|e| format!(".{}", e.to_string_lossy()))
            .unwrap_or_default();
        let rel = format!("inputs/{role}{ext}");
        fs::copy(src, self.path.join(&rel)).map_err(|e| format!("{}: {e}", src.display()))?;
        Ok(InputFile {
            original: src.display().to_string(),
            file: rel.clone(),
            sha256: sha256_file(&self.path.join(&rel))?,
        })
    }

    /// An input's copy, checked against the SHA-256 the manifest recorded.
    pub fn input(&self, m: &Manifest, role: &str) -> Res<PathBuf> {
        let rec = m
            .inputs
            .get(role)
            .ok_or_else(|| format!("the run has no input '{role}'"))?;
        let p = self.path.join(&rec.file);
        let h = sha256_file(&p)?;
        if h != rec.sha256 {
            return Err(format!(
                "{}: its SHA-256 differs from the one the manifest recorded; the run's inputs \
                 must not change",
                p.display()
            )
            .into());
        }
        Ok(p)
    }
}

/// The SHA-256 of a file, in hexadecimal.
pub fn sha256_file(p: &Path) -> Res<String> {
    let bytes = fs::read(p).map_err(|e| format!("{}: {e}", p.display()))?;
    let d = Sha256::digest(&bytes);
    Ok(d.iter().map(|b| format!("{b:02x}")).collect())
}

/// The current time in UTC, as `2026-12-05T14:03:00Z`.
pub fn now_utc() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    // civil date from days since 1970-01-01 (H. Hinnant's algorithm)
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60
    )
}

/// A seed when the settings give none: from the clock and the process, recorded in the manifest
/// so that the run can be repeated.
pub fn fresh_seed() -> u64 {
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64)
        .unwrap_or(0);
    // keep it within R's integer range, so that the same number can be given to R
    (t ^ (std::process::id() as u64).rotate_left(32)) % 2_147_483_647
}

/// A number as the run folder's files write it: `NA`, `Inf` or `-Inf`, otherwise the shortest
/// decimal that reads back into the same double (in exponent form only when very small or large).
pub fn num(v: f64) -> String {
    if v.is_nan() {
        "NA".to_string()
    } else if v.is_infinite() {
        if v > 0.0 { "Inf" } else { "-Inf" }.to_string()
    } else if v == 0.0 || (1e-4..1e15).contains(&v.abs()) {
        format!("{v}")
    } else {
        format!("{v:e}")
    }
}

/// Writes the draws of a chain from stored draw `from` on: appends to its `world.csv` and
/// `countries.csv` (creating them, with their header, when `from` is 0).
pub fn write_chain(dir: &Path, d: &Draws, codes: &[i64], from: usize) -> Res<()> {
    fs::create_dir_all(dir)?;
    let open = |name: &str, header: String| -> Res<BufWriter<File>> {
        let p = dir.join(name);
        let f = if from == 0 {
            let mut f = File::create(&p)?;
            writeln!(f, "{header}")?;
            f
        } else {
            OpenOptions::new().append(true).open(&p)?
        };
        Ok(BufWriter::with_capacity(1 << 20, f))
    };
    let mut w = open("world.csv", format!("iter,{}", WORLD_NAMES.join(",")))?;
    let mut c = open(
        "countries.csv",
        format!("iter,country_code,{}", COUNTRY_NAMES.join(",")),
    )?;
    let nc = d.n_countries;
    if codes.len() != nc {
        return Err(format!("{} codes for {nc} populations", codes.len()).into());
    }
    for k in from..d.len() {
        write!(w, "{}", d.iters[k])?;
        for v in &d.world[k] {
            write!(w, ",{}", num(*v))?;
        }
        writeln!(w)?;
        for (j, code) in codes.iter().enumerate() {
            write!(c, "{},{code}", d.iters[k])?;
            for v in &d.countries[k * nc + j] {
                write!(c, ",{}", num(*v))?;
            }
            writeln!(c)?;
        }
    }
    w.flush()?;
    c.flush()?;
    Ok(())
}

fn parse_line(line: &str, n: usize, path: &Path, row: usize) -> Res<Vec<f64>> {
    let v: Vec<f64> = line
        .split(',')
        .map(lifex_io::parse_r_number)
        .collect::<Result<_, _>>()
        .map_err(|e| format!("{}, row {row}: {e}", path.display()))?;
    if v.len() != n {
        return Err(format!("{}, row {row}: {} fields, not {n}", path.display(), v.len()).into());
    }
    Ok(v)
}

/// Reads a chain's draws for the populations `codes`, in that order.
pub fn read_chain(dir: &Path, codes: &[i64]) -> Res<Draws> {
    let wp = dir.join("world.csv");
    let f = BufReader::with_capacity(
        1 << 20,
        File::open(&wp).map_err(|e| format!("{}: {e}", wp.display()))?,
    );
    let mut d = Draws {
        n_countries: codes.len(),
        ..Default::default()
    };
    for (i, line) in f.lines().enumerate().skip(1) {
        let line = line?;
        let v = parse_line(&line, 14, &wp, i + 1)?;
        d.iters.push(v[0] as u64);
        let mut w = [0.0; 13];
        w.copy_from_slice(&v[1..]);
        d.world.push(w);
    }
    let index: std::collections::HashMap<i64, usize> =
        codes.iter().enumerate().map(|(j, &c)| (c, j)).collect();
    let n = d.iters.len();
    let nc = codes.len();
    d.countries = vec![[f64::NAN; 6]; n * nc];
    let mut seen = vec![0usize; nc];
    let cp = dir.join("countries.csv");
    let f = BufReader::with_capacity(
        1 << 20,
        File::open(&cp).map_err(|e| format!("{}: {e}", cp.display()))?,
    );
    let mut k = 0usize;
    let mut last_iter = None;
    for (i, line) in f.lines().enumerate().skip(1) {
        let line = line?;
        let v = parse_line(&line, 8, &cp, i + 1)?;
        let iter = v[0] as u64;
        if last_iter.is_some_and(|l| l != iter) {
            k += 1;
        }
        last_iter = Some(iter);
        if k >= n || d.iters[k] != iter {
            return Err(format!(
                "{}, row {}: iteration {iter} does not follow world.csv",
                cp.display(),
                i + 1
            )
            .into());
        }
        let code = v[1] as i64;
        let Some(&j) = index.get(&code) else {
            continue;
        };
        let mut p: DlPars = [0.0; 6];
        p.copy_from_slice(&v[2..]);
        d.countries[k * nc + j] = p;
        seen[j] += 1;
    }
    for (j, &s) in seen.iter().enumerate() {
        if s != n {
            return Err(format!(
                "{}: population {} has {s} draws, not {n}",
                cp.display(),
                codes[j]
            )
            .into());
        }
    }
    Ok(d)
}

/// What `continue` needs to resume a chain exactly where it stopped: the state, each random
/// stream's position, the counts of rare events and the time spent.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ChainState {
    pub iter: u64,
    pub thin: u64,
    pub seconds: f64,
    pub world: [f64; 13],
    pub countries: Vec<[f64; 6]>,
    pub country_codes: Vec<i64>,
    /// ChaCha20 word positions, as decimal strings (128-bit).
    pub rng_world: String,
    pub rng_countries: Vec<String>,
    pub events: [u64; 5],
}

pub fn events_array(e: &Events) -> [u64; 5] {
    [
        e.rnorm_trunc_maxit,
        e.rgamma_ltrunc_maxit,
        e.world_delta_retries,
        e.country_delta_retries,
        e.delta_sweeps_exhausted,
    ]
}

pub fn events_from(a: &[u64; 5]) -> Events {
    Events {
        rnorm_trunc_maxit: a[0],
        rgamma_ltrunc_maxit: a[1],
        world_delta_retries: a[2],
        country_delta_retries: a[3],
        delta_sweeps_exhausted: a[4],
    }
}

/// Saves a chain's state.
pub fn save_state(dir: &Path, r: &ChainRunner, codes: &[i64]) -> Res<()> {
    let s = ChainState {
        iter: r.iter,
        thin: r.thin,
        seconds: r.seconds,
        world: r.state.world.to_array(),
        countries: r.state.countries.clone(),
        country_codes: codes.to_vec(),
        rng_world: r.rng.world.get_word_pos().to_string(),
        rng_countries: r
            .rng
            .countries
            .iter()
            .map(|s| s.get_word_pos().to_string())
            .collect(),
        events: events_array(&r.events),
    };
    write_state(dir, &s)
}

/// Writes `state.json`.  Its doubles are the shortest decimals that read back into the same
/// doubles, and serde_json's `float_roundtrip` feature (the workspace's) reads them back exactly,
/// so that a continued chain goes on from the very state it stopped at.
pub fn write_state(dir: &Path, s: &ChainState) -> Res<()> {
    let tmp = dir.join("state.json.tmp");
    fs::write(&tmp, serde_json::to_string(s)? + "\n")?;
    fs::rename(&tmp, dir.join("state.json"))?;
    Ok(())
}

pub fn read_state(dir: &Path) -> Res<ChainState> {
    let p = dir.join("state.json");
    let text = fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))?;
    Ok(serde_json::from_str(&text).map_err(|e| format!("{}: {e}", p.display()))?)
}

/// Restores a chain runner from its saved state and draws, its streams where they stopped.
pub fn restore_runner(
    model: &lifex_core::mcmc::Model,
    s: &ChainState,
    draws: Draws,
    seed: u64,
    chain: usize,
    cfg: lifex_core::mcmc::SweepConfig,
) -> Res<ChainRunner> {
    let state = State {
        world: World::from_array(&s.world),
        countries: s.countries.clone(),
    };
    let mut r = ChainRunner::new(model, state, s.thin, seed, chain, cfg);
    let pos =
        |t: &str| -> Res<u128> { Ok(t.parse::<u128>().map_err(|e| format!("state.json: {e}"))?) };
    set_pos(&mut r.rng.world, pos(&s.rng_world)?);
    if s.rng_countries.len() != r.rng.countries.len() {
        return Err("state.json: the number of populations differs from the run's".into());
    }
    for (st, t) in r.rng.countries.iter_mut().zip(&s.rng_countries) {
        set_pos(st, pos(t)?);
    }
    r.draws = draws;
    r.iter = s.iter;
    r.events = events_from(&s.events);
    r.seconds = s.seconds;
    Ok(r)
}

fn set_pos(s: &mut Stream, pos: u128) {
    s.set_word_pos(pos);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_chain_state_reads_back_bit_for_bit() {
        // doubles of the sizes a chain's state holds, about one in ten of which serde_json's
        // default parser reads one unit in the last place away from the double written
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            ((x >> 11) as f64 / (1u64 << 53) as f64) * 10f64.powi((x & 7) as i32 - 3)
        };
        let world: [f64; 13] = std::array::from_fn(|_| next());
        let countries: Vec<[f64; 6]> = (0..500).map(|_| std::array::from_fn(|_| next())).collect();
        let s = ChainState {
            iter: 1001,
            thin: 10,
            seconds: next(),
            world,
            countries,
            country_codes: (1..=500).collect(),
            rng_world: u128::MAX.to_string(),
            rng_countries: vec!["340282366920938463463374607431768211455".into(); 500],
            events: [1, 2, 3, 4, 5],
        };
        let dir = std::env::temp_dir().join(format!("lifex-state-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        write_state(&dir, &s).unwrap();
        let back = read_state(&dir).unwrap();
        fs::remove_dir_all(&dir).unwrap();
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&back.world), bits(&s.world));
        assert_eq!(back.countries.len(), s.countries.len());
        for (a, b) in back.countries.iter().zip(&s.countries) {
            assert_eq!(bits(a), bits(b));
        }
        assert_eq!(back.seconds.to_bits(), s.seconds.to_bits());
        assert_eq!(back.rng_world, s.rng_world);
        assert_eq!(back.events, s.events);
    }

    #[test]
    fn utc_time_is_formatted() {
        let t = now_utc();
        assert_eq!(t.len(), 20);
        assert!(t.starts_with("20") && t.ends_with('Z'));
    }
}
