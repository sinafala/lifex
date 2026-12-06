//! A run's settings: the TOML file of `lifex run` and `lifex fit`, with bayesLife's defaults.
//!
//! The names follow bayesLife's arguments (`run.e0.mcmc`, `e0.predict`, `run.e0.mcmc.extra`,
//! `e0.jmale.estimate`, `e0.diagnose`) in snake case; `[mcmc_options]` takes `e0mcmc.options()`'s
//! names, nested names joined by dots.  Paths are relative to the TOML file's folder.  An unknown
//! key is an error, so that a misspelt setting does not pass silently.

use crate::fixes::Fixes;
use crate::input::Format;
use lifex_core::options::Options;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// The TOML file as written.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConfigFile {
    pub data: DataConfig,
    #[serde(default)]
    pub mcmc: McmcConfig,
    /// bayesLife's `mcmc.options`, by `e0mcmc.options()`'s names (`"Triangle.c.prior.up"` or the
    /// nested tables TOML makes of a dotted key).
    #[serde(default)]
    pub mcmc_options: toml::Table,
    #[serde(default)]
    pub extra: Option<ExtraConfig>,
    #[serde(default)]
    pub predict: PredictConfig,
    #[serde(default)]
    pub gap: GapConfig,
    #[serde(default)]
    pub diagnose: DiagnoseConfig,
    #[serde(default)]
    pub fixes: toml::Table,
    /// A set of fixes by name (`"mdmx"`), applied before `[fixes]`.
    #[serde(default)]
    pub profile: Option<String>,
    #[serde(default)]
    pub output: OutputConfig,
}

/// `run.e0.mcmc`'s data arguments.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct DataConfig {
    /// Female e0 (`my.e0.file`).
    pub female: PathBuf,
    /// Male e0, for the gap model and the male projection.
    #[serde(default)]
    pub male: Option<PathBuf>,
    /// `wide` (bayesLife's layout) or `long`; detected from the header if not given.
    #[serde(default)]
    pub format: Option<Format>,
    #[serde(default = "d_start_year")]
    pub start_year: i32,
    #[serde(default = "d_present_year")]
    pub present_year: i32,
    #[serde(default)]
    pub constant_variance: bool,
    /// bayesLife's `mcmc.options$include.hiv.countries`: include code 3 joins the estimation.
    #[serde(default)]
    pub include_hiv_countries: bool,
    /// Per-country bounds in the layout of bayesLife's `country.overwrites`.
    #[serde(default)]
    pub country_overwrites: Option<PathBuf>,
    /// Supplemental e0 before the file's years, in the e0 file's layout (bayesLife reads such data
    /// from WPP 2022 and later).
    #[serde(default)]
    pub supplemental: Option<PathBuf>,
}

fn d_start_year() -> i32 {
    1873
}
fn d_present_year() -> i32 {
    2020
}

/// The sampler's kernel.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum KernelChoice {
    /// The same quantity on the log scale with cached terms (lifex's default).
    #[default]
    Fast,
    /// bayesLife's C code operation by operation.
    Exact,
}

impl KernelChoice {
    pub fn name(self) -> &'static str {
        match self {
            KernelChoice::Fast => "fast",
            KernelChoice::Exact => "exact",
        }
    }
    pub fn kernel(self) -> lifex_core::mcmc::Kernel {
        match self {
            KernelChoice::Fast => lifex_core::mcmc::Kernel::Fast,
            KernelChoice::Exact => lifex_core::mcmc::Kernel::Exact,
        }
    }
}

/// When the chains stop.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum Convergence {
    /// `iter` iterations (bayesLife's default).
    #[default]
    None,
    /// bayesLife's `iter = "auto"`: Raftery-Lewis through `e0.diagnose`, the chains continued by
    /// `iter_incr` until it is met, at most `max_loops` runs (`[mcmc.auto]`).
    BayeslifeAuto,
    /// MDMx's loop (`[mcmc.mdmx]`).
    Mdmx,
}

impl Convergence {
    pub fn name(self) -> &'static str {
        match self {
            Convergence::None => "none",
            Convergence::BayeslifeAuto => "bayeslife-auto",
            Convergence::Mdmx => "mdmx",
        }
    }
}

/// `iter`: a number of iterations, or `"auto"` as in bayesLife.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(untagged)]
pub enum Iter {
    N(u64),
    Auto(AutoWord),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum AutoWord {
    Auto,
}

/// `run.e0.mcmc`'s sampler arguments.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct McmcConfig {
    #[serde(default = "d_nr_chains")]
    pub nr_chains: usize,
    #[serde(default = "d_iter")]
    pub iter: Iter,
    #[serde(default = "d_thin")]
    pub thin: u64,
    /// The run's seed; without one, lifex picks one and records it in the manifest.
    #[serde(default)]
    pub seed: Option<u64>,
    /// Threads; the draws do not depend on them.  Default: one per chain, at most the cores.
    #[serde(default)]
    pub threads: Option<usize>,
    #[serde(default)]
    pub kernel: KernelChoice,
    #[serde(default)]
    pub convergence: Convergence,
    #[serde(default)]
    pub auto: AutoConfig,
    #[serde(default)]
    pub mdmx: MdmxConfig,
}

fn d_nr_chains() -> usize {
    3
}
fn d_iter() -> Iter {
    Iter::N(160_000)
}
fn d_thin() -> u64 {
    10
}

impl Default for McmcConfig {
    fn default() -> Self {
        McmcConfig {
            nr_chains: d_nr_chains(),
            iter: d_iter(),
            thin: d_thin(),
            seed: None,
            threads: None,
            kernel: KernelChoice::default(),
            convergence: Convergence::default(),
            auto: AutoConfig::default(),
            mdmx: MdmxConfig::default(),
        }
    }
}

/// bayesLife's `auto.conf` (`e0mcmc.options()$auto.conf`).
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct AutoConfig {
    pub max_loops: usize,
    pub iter: u64,
    pub iter_incr: u64,
    pub nr_chains: usize,
    /// `e0.diagnose`'s thinning and burn-in.
    pub thin: u64,
    pub burnin: u64,
}

impl Default for AutoConfig {
    fn default() -> Self {
        AutoConfig {
            max_loops: 5,
            iter: 160_000,
            iter_incr: 20_000,
            nr_chains: 3,
            thin: 225,
            burnin: 10_000,
        }
    }
}

/// MDMx's convergence loop (`R/bayeslife_forecast.R`): every world parameter but k and lambda_k
/// with R-hat at most `rhat_max`, and the chains' forecasts of each population's female e0 at the
/// check year (with common random numbers) within `tol_median` (median) and `tol_bounds` (2.5 %
/// and 97.5 %) of each other; otherwise `iter_incr` more iterations, at most `max_loops` checks.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct MdmxConfig {
    pub iter_incr: u64,
    pub max_loops: usize,
    pub rhat_max: f64,
    pub tol_median: f64,
    pub tol_bounds: f64,
    /// Raftery-Lewis's thinning (reported, not used by the rule).
    pub diag_thin: u64,
    /// Default: `[predict] end_year`.
    pub check_year: Option<i32>,
    /// Default: `[predict] burnin`.
    pub burnin: Option<u64>,
}

impl Default for MdmxConfig {
    fn default() -> Self {
        MdmxConfig {
            iter_incr: 160_000,
            max_loops: 5,
            rhat_max: 1.05,
            tol_median: 0.10,
            tol_bounds: 0.20,
            diag_thin: 100,
            check_year: None,
            burnin: None,
        }
    }
}

/// `run.e0.mcmc.extra`'s arguments.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ExtraConfig {
    /// The e0 file (`my.e0.file`); default: the run's female file.
    #[serde(default)]
    pub e0: Option<PathBuf>,
    #[serde(default)]
    pub format: Option<Format>,
    /// `countries`: with a file, bayesLife processes every population of it that is not in the
    /// estimation whatever is listed here; lifex checks that these are in the file.
    #[serde(default)]
    pub countries: Vec<i64>,
    #[serde(default)]
    pub burnin: u64,
    #[serde(default = "d_one")]
    pub thin: u64,
    #[serde(default)]
    pub country_overwrites: Option<PathBuf>,
    /// Default: the run's seed (plus the number of earlier extra steps).
    #[serde(default)]
    pub seed: Option<u64>,
}

fn d_one() -> u64 {
    1
}

/// `e0.predict`'s arguments.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct PredictConfig {
    #[serde(default = "d_end_year")]
    pub end_year: i32,
    #[serde(default = "d_burnin")]
    pub burnin: u64,
    /// Default: the smaller of the stored draws and 2,000.
    #[serde(default)]
    pub nr_traj: Option<usize>,
    /// Default: the run's seed.
    #[serde(default)]
    pub seed: Option<u64>,
    /// `predict.jmale`: the male projection through the gap model (needs `[data] male`).
    #[serde(default = "d_true")]
    pub jmale: bool,
    /// Write every trajectory (`trajectories.csv.gz`), as well as the quantiles.
    #[serde(default)]
    pub trajectories: bool,
    /// Whether `lifex run` predicts.
    #[serde(default = "d_true")]
    pub run: bool,
}

fn d_end_year() -> i32 {
    2100
}
fn d_burnin() -> u64 {
    10_000
}
fn d_true() -> bool {
    true
}

impl Default for PredictConfig {
    fn default() -> Self {
        PredictConfig {
            end_year: d_end_year(),
            burnin: d_burnin(),
            nr_traj: None,
            seed: None,
            jmale: true,
            trajectories: false,
            run: true,
        }
    }
}

/// `e0.jmale.estimate`'s and `e0.jmale.predict`'s arguments that lifex ports.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct GapConfig {
    pub max_e0_eq1: f64,
    pub max_e0_eq1_pred: f64,
    pub gap_lim: [f64; 2],
}

impl Default for GapConfig {
    fn default() -> Self {
        GapConfig {
            max_e0_eq1: 83.0,
            max_e0_eq1_pred: 86.0,
            gap_lim: [0.0, 18.0],
        }
    }
}

/// `e0.diagnose`'s arguments.
#[derive(Clone, Debug, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields, default)]
pub struct DiagnoseConfig {
    pub thin: u64,
    pub burnin: u64,
    /// Whether `lifex run` diagnoses (a failure is reported, not fatal).
    pub run: bool,
}

impl Default for DiagnoseConfig {
    fn default() -> Self {
        DiagnoseConfig {
            thin: 225,
            burnin: 10_000,
            run: true,
        }
    }
}

/// Where the run goes.
#[derive(Clone, Debug, Deserialize, Serialize, Default)]
#[serde(deny_unknown_fields)]
pub struct OutputConfig {
    /// The run folder (default `lifex.output` beside the TOML file).
    #[serde(default)]
    pub dir: Option<PathBuf>,
    /// Replace an existing run folder (bayesLife's `replace.output`).
    #[serde(default)]
    pub replace: bool,
}

/// A run's settings once read and resolved: what the manifest records and every later command
/// reads.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Settings {
    pub data: DataConfig,
    pub mcmc: McmcConfig,
    /// `[mcmc_options]` flattened to bayesLife's names; in a run's manifest, every option's value
    /// in force (bayesLife's defaults with `[mcmc_options]`).  JSON has no infinities, so an
    /// infinite bound is written as the string `"Inf"` (or `"-Inf"`).
    #[serde(with = "option_values")]
    pub mcmc_options: BTreeMap<String, Vec<f64>>,
    pub extra: Option<ExtraConfig>,
    pub predict: PredictConfig,
    pub gap: GapConfig,
    pub diagnose: DiagnoseConfig,
    pub fixes: Fixes,
}

/// `Settings::mcmc_options` in JSON: finite values as numbers, infinite ones as `"Inf"` and
/// `"-Inf"`, as the run folder's CSV files write them (JSON has no infinities).
mod option_values {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    use std::collections::BTreeMap;

    #[derive(Serialize, Deserialize)]
    #[serde(untagged)]
    enum Value {
        Number(f64),
        Text(String),
    }

    pub fn serialize<S: Serializer>(
        m: &BTreeMap<String, Vec<f64>>,
        s: S,
    ) -> Result<S::Ok, S::Error> {
        let out: BTreeMap<&String, Vec<Value>> = m
            .iter()
            .map(|(k, v)| {
                let v = v
                    .iter()
                    .map(|&x| {
                        if x.is_finite() {
                            Value::Number(x)
                        } else {
                            Value::Text(crate::runfolder::num(x))
                        }
                    })
                    .collect();
                (k, v)
            })
            .collect();
        out.serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        d: D,
    ) -> Result<BTreeMap<String, Vec<f64>>, D::Error> {
        let m = BTreeMap::<String, Vec<Value>>::deserialize(d)?;
        m.into_iter()
            .map(|(k, v)| {
                let v = v
                    .into_iter()
                    .map(|x| match x {
                        Value::Number(x) => Ok(x),
                        Value::Text(t) if t == "Inf" => Ok(f64::INFINITY),
                        Value::Text(t) if t == "-Inf" => Ok(f64::NEG_INFINITY),
                        Value::Text(t) => Err(serde::de::Error::custom(format!(
                            "mcmc_options {k}: '{t}' is not a number"
                        ))),
                    })
                    .collect::<Result<Vec<f64>, D::Error>>()?;
                Ok((k, v))
            })
            .collect()
    }
}

impl Settings {
    /// The settings with every default that is known when the run is made filled in, as the
    /// manifest records them: the seed (`seed`), the e0 file's layout (`format`), every option in
    /// force (`[mcmc_options]`), the prediction's seed and the `mdmx` rule's check year and
    /// burn-in.  The values are those the defaults give, so nothing computed changes.  Left as
    /// they are: `threads` (the results do not depend on them) and `[predict] nr_traj`, whose
    /// default depends on the chains' length when predicting (each prediction records it).
    pub fn with_defaults(mut self, seed: u64, format: Format) -> Res<Self> {
        self.mcmc.seed = Some(seed);
        self.data.format = Some(format);
        let o = self.options(Vec::new())?;
        self.mcmc_options = Options::NAMES
            .iter()
            .map(|&n| {
                let v = o
                    .get(n)
                    .expect("Options::get takes every name of Options::NAMES");
                (n.to_string(), v)
            })
            .collect();
        self.predict.seed.get_or_insert(seed);
        let x = &mut self.mcmc.mdmx;
        x.check_year.get_or_insert(self.predict.end_year);
        x.burnin.get_or_insert(self.predict.burnin);
        Ok(self)
    }

    /// The run's seed (set when the run is created).
    pub fn seed(&self) -> u64 {
        self.mcmc
            .seed
            .expect("the seed is set when the run is created")
    }

    /// The options of the run: bayesLife's annual defaults with `[mcmc_options]`, and the
    /// country overwrites read from `overwrites`.
    pub fn options(&self, overwrites: Vec<lifex_core::options::CountryOverwrite>) -> Res<Options> {
        let mut o = Options::annual();
        for (name, values) in &self.mcmc_options {
            o.set(name, values).map_err(|e| option_help(name, e))?;
        }
        o.country_overwrites = overwrites;
        Ok(o)
    }

    /// The iterations and chains of the first run of the sampler.
    pub fn first_run(&self) -> (u64, usize) {
        match (self.mcmc.convergence, self.mcmc.iter) {
            // bayesLife's iter = "auto" takes auto.conf's iterations and chains
            (Convergence::BayeslifeAuto, _) | (_, Iter::Auto(_)) => {
                (self.mcmc.auto.iter, self.mcmc.auto.nr_chains)
            }
            (_, Iter::N(n)) => (n, self.mcmc.nr_chains),
        }
    }

    pub fn convergence(&self) -> Convergence {
        match self.mcmc.iter {
            Iter::Auto(_) => Convergence::BayeslifeAuto,
            Iter::N(_) => self.mcmc.convergence,
        }
    }
}

/// A clearer message for bayesLife's options that live elsewhere in lifex.
fn option_help(
    name: &str,
    e: lifex_core::options::OptionError,
) -> Box<dyn std::error::Error + Send + Sync> {
    let elsewhere = match name {
        n if n.starts_with("auto.conf") => Some("set it in [mcmc.auto]"),
        "country.overwrites" => Some("give a file as [data] country_overwrites"),
        "include.hiv.countries" => Some("set [data] include_hiv_countries"),
        "buffer.size" => Some("lifex has no buffer; it is not needed"),
        _ => None,
    };
    match elsewhere {
        Some(h) => format!("[mcmc_options] {name}: {h}").into(),
        None => format!("[mcmc_options] {e}").into(),
    }
}

/// Flattens `[mcmc_options]` to bayesLife's names: nested tables joined by dots; a number or an
/// array of numbers (an empty array removes a starting value).
pub fn flatten_options(table: &toml::Table) -> Res<BTreeMap<String, Vec<f64>>> {
    fn walk(prefix: &str, t: &toml::Table, out: &mut BTreeMap<String, Vec<f64>>) -> Res<()> {
        for (k, v) in t {
            let key = if prefix.is_empty() {
                k.clone()
            } else {
                format!("{prefix}.{k}")
            };
            let num = |x: &toml::Value| -> Res<f64> {
                match x {
                    toml::Value::Integer(i) => Ok(*i as f64),
                    toml::Value::Float(f) => Ok(*f),
                    _ => Err(format!("[mcmc_options] {key}: values must be numbers").into()),
                }
            };
            match v {
                toml::Value::Table(sub) => walk(&key, sub, out)?,
                toml::Value::Array(a) => {
                    let vals = a.iter().map(num).collect::<Res<Vec<f64>>>()?;
                    out.insert(key, vals);
                }
                other => {
                    let x = num(other)?;
                    out.insert(key, vec![x]);
                }
            }
        }
        Ok(())
    }
    let mut out = BTreeMap::new();
    walk("", table, &mut out)?;
    Ok(out)
}

/// Reads a TOML file and resolves it: paths made absolute (relative to the file's folder), the
/// options flattened and checked, the profile and fixes applied, then `extra_fixes` (from the
/// command line).  Returns the settings and the run folder.
pub fn load(
    path: &Path,
    profile: Option<&str>,
    extra_fixes: &[String],
) -> Res<(Settings, PathBuf, bool)> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let cfg: ConfigFile = toml::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    let base = path
        .parent()
        .map(|p| {
            if p.as_os_str().is_empty() {
                Path::new(".")
            } else {
                p
            }
        })
        .unwrap_or(Path::new("."));
    let base = std::fs::canonicalize(base).map_err(|e| format!("{}: {e}", base.display()))?;
    let abs = |p: &Path| -> PathBuf {
        if p.is_absolute() {
            p.to_path_buf()
        } else {
            base.join(p)
        }
    };
    let mut data = cfg.data.clone();
    data.female = abs(&data.female);
    data.male = data.male.as_deref().map(abs);
    data.country_overwrites = data.country_overwrites.as_deref().map(abs);
    data.supplemental = data.supplemental.as_deref().map(abs);
    let extra = cfg.extra.clone().map(|mut x| {
        x.e0 = x.e0.as_deref().map(abs);
        x.country_overwrites = x.country_overwrites.as_deref().map(abs);
        x
    });
    let mut fixes = match profile.or(cfg.profile.as_deref()) {
        Some(p) => Fixes::profile(p)?,
        None => Fixes::default(),
    };
    fixes.set_table(&cfg.fixes)?;
    for f in extra_fixes {
        fixes.set_arg(f)?;
    }
    let settings = Settings {
        data,
        mcmc: cfg.mcmc.clone(),
        mcmc_options: flatten_options(&cfg.mcmc_options)?,
        extra,
        predict: cfg.predict.clone(),
        gap: cfg.gap.clone(),
        diagnose: cfg.diagnose.clone(),
        fixes,
    };
    validate(&settings)?;
    // the options are checked now, before anything is written
    settings.options(Vec::new())?;
    let out = cfg
        .output
        .dir
        .as_deref()
        .map(abs)
        .unwrap_or_else(|| base.join("lifex.output"));
    Ok((settings, out, cfg.output.replace))
}

/// Settings that bayesLife would refuse, or that lifex cannot run.
pub fn validate(s: &Settings) -> Res<()> {
    let m = &s.mcmc;
    if m.nr_chains == 0 || m.auto.nr_chains == 0 {
        return Err("nr_chains must be at least 1".into());
    }
    if m.thin == 0 {
        return Err("thin must be at least 1".into());
    }
    if let Iter::N(0) = m.iter {
        return Err("iter must be at least 1".into());
    }
    if matches!(m.iter, Iter::Auto(_)) && m.convergence == Convergence::Mdmx {
        return Err(
            "iter = \"auto\" is bayesLife's convergence rule; it cannot be combined with \
                    convergence = \"mdmx\""
                .into(),
        );
    }
    if m.threads == Some(0) {
        return Err("threads must be at least 1".into());
    }
    if s.data.start_year > s.data.present_year {
        return Err(format!(
            "start_year {} is after present_year {}",
            s.data.start_year, s.data.present_year
        )
        .into());
    }
    if s.predict.end_year <= s.data.present_year {
        return Err(format!(
            "[predict] end_year {} must be after present_year {}",
            s.predict.end_year, s.data.present_year
        )
        .into());
    }
    if let Some(x) = &s.extra {
        if x.thin == 0 {
            return Err("[extra] thin must be at least 1".into());
        }
        if s.data.supplemental.is_some() {
            return Err(lifex_core::data::DataError::SupplementalWithExtra
                .to_string()
                .into());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_flatten_from_either_form() {
        let a: toml::Table =
            toml::from_str("\"Triangle.c.prior.up\" = [90, 95, 45, 95]\nnu = 5\n").unwrap();
        let b: toml::Table =
            toml::from_str("nu = 5.0\n[Triangle.c]\nprior.up = [90.0, 95, 45, 95]\n").unwrap();
        let fa = flatten_options(&a).unwrap();
        assert_eq!(fa, flatten_options(&b).unwrap());
        assert_eq!(fa["Triangle.c.prior.up"], [90.0, 95.0, 45.0, 95.0]);
        let bad: toml::Table = toml::from_str("nu = \"five\"").unwrap();
        assert!(flatten_options(&bad).is_err());
    }

    #[test]
    fn the_defaults_are_bayeslifes() {
        let cfg: ConfigFile = toml::from_str("[data]\nfemale = \"f.txt\"\n").unwrap();
        assert_eq!((cfg.data.start_year, cfg.data.present_year), (1873, 2020));
        assert_eq!(cfg.mcmc.nr_chains, 3);
        assert_eq!(cfg.mcmc.iter, Iter::N(160_000));
        assert_eq!(cfg.mcmc.thin, 10);
        assert_eq!(cfg.mcmc.auto, AutoConfig::default());
        assert_eq!((cfg.predict.end_year, cfg.predict.burnin), (2100, 10_000));
        assert_eq!((cfg.diagnose.thin, cfg.diagnose.burnin), (225, 10_000));
        let auto: ConfigFile =
            toml::from_str("[data]\nfemale = \"f.txt\"\n[mcmc]\niter = \"auto\"\n").unwrap();
        assert_eq!(auto.mcmc.iter, Iter::Auto(AutoWord::Auto));
        assert!(toml::from_str::<ConfigFile>("[data]\nfemale = \"f\"\nstart = 1950\n").is_err());
    }
}
