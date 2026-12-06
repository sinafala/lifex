//! The fixes lifex offers, each a named option tied to the upstream issue it answers.  Every fix
//! is off by default, so that a run reproduces bayesLife 5.3-1, bayesTFR 7.4-5 and MortCast 2.8-0
//! as published (`docs/fidelity.md`); `--profile mdmx` turns on the set MDMx uses.
//!
//! On the command line a fix is `--fix NAME[=VALUE]`; in a run's TOML file it is a key of the
//! `[fixes]` table.  Every fix in force is written to the run's `manifest.json`.

use lifex_core::gap::GapOptions;
use lifex_core::mortcast::{AxIndex, UnreachableTarget};
use lifex_core::projection::{LowerBound, TrajectorySettings};
use serde::{Deserialize, Serialize};

/// bayesLife's own annual value of equation 2's sigma (`subnat.gap.estimates(annual = TRUE)`),
/// which MDMx substitutes when the data cannot estimate it.
pub const BAYESLIFE_EQ2_SIGMA: f64 = 0.3429213;

/// The fixes' names, in the order of `docs/fidelity.md`'s table.
pub const NAMES: &[&str] = &[
    "lower_bound",
    "stop_negative_e0",
    "gap_ref_year",
    "gap_min_e0d75",
    "gap_eq2_sigma_fallback",
    "impute_male_beyond_projection",
    "extra_from_all_chains",
    "raftery_skip_constant",
    "mortcast_ax",
    "mortcast_unreachable",
];

/// The commands each fix acts in, besides `run` and `fit` (whose fixes stay in force for the
/// run's later commands): what each of those commands' `--fix` takes.  MortCast's fixes act in
/// `lifex mortcast` only, which does not read a run folder.
pub fn commands(name: &str) -> &'static [&'static str] {
    match name {
        "lower_bound" | "stop_negative_e0" => &["predict"],
        "gap_ref_year" | "gap_min_e0d75" | "gap_eq2_sigma_fallback" => {
            &["predict", "gap estimate", "gap predict"]
        }
        "impute_male_beyond_projection" => &["predict", "gap predict"],
        "extra_from_all_chains" => &["extra"],
        "raftery_skip_constant" => &["diagnose"],
        "mortcast_ax" | "mortcast_unreachable" => &["mortcast"],
        _ => &[],
    }
}

/// Checks the `--fix` arguments given to `command` (`predict`, `gap estimate`, `gap predict`,
/// `extra`, `diagnose` or `mortcast`): a fix that does nothing there is an error that says where
/// it acts, rather than a setting silently ignored.
pub fn check_for(command: &str, args: &[String]) -> Result<(), FixError> {
    for a in args {
        let name = a.split_once('=').map_or(a.as_str(), |(n, _)| n).trim();
        if !NAMES.contains(&name) {
            return Err(FixError::Unknown(name.to_string()));
        }
        let acts = commands(name);
        if !acts.contains(&command) {
            let list: Vec<String> = acts.iter().map(|c| format!("`lifex {c}`")).collect();
            let fit = if acts == ["mortcast"] {
                ""
            } else {
                ", or to `lifex fit` or `lifex run`, where it stays in force for the run's later \
                 commands"
            };
            return Err(FixError::NotHere {
                name: name.to_string(),
                command: command.to_string(),
                acts: format!("{}{fit}", list.join(", ")),
            });
        }
    }
    Ok(())
}

/// The year of the gap model's covariate (bayesLife issue #10).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RefYear {
    /// This year for every run.
    Year(i32),
    /// MDMx's rule (its BL-5 and BL-19): when bayesLife's covariate year is observed in fewer
    /// than half of the e0 file's populations, the latest first observed year of the file's
    /// populations; otherwise bayesLife's year.
    Mdmx,
}

/// When equation 1 leaves out its (e0F - 75)+ term (bayesLife issue #11).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum MinE0d75 {
    /// When fewer population-years than this have female e0 in (75, 83].
    Count(usize),
    /// MDMx's rule (its BL-6): 10, applied only when MDMx's rule for the covariate year applies.
    Mdmx,
}

/// The fixes in force.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Fixes {
    /// bayesLife #9 (MDMx's BL-16): a trajectory's error that would take female e0 below `lower`
    /// is redrawn, up to `max_tries` draws in all, and e0 is set to the bound if every draw fails.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lower_bound: Option<Bound>,
    /// bayesLife #9: a female trajectory that falls below e0 0 in the year before its last stops
    /// the prediction, as it does in any earlier year (bayesLife: the last year is NaN, with the
    /// warning "NAs produced", and the prediction goes on).
    #[serde(default, skip_serializing_if = "is_false")]
    pub stop_negative_e0: bool,
    /// bayesLife #10 (MDMx's BL-5, BL-19).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_ref_year: Option<RefYear>,
    /// bayesLife #11 (MDMx's BL-6).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_min_e0d75: Option<MinE0d75>,
    /// bayesLife #11: equation 2's sigma when it cannot be estimated.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_eq2_sigma_fallback: Option<f64>,
    /// Not reported upstream: the male projection fills every male year between a population's
    /// last male observation and the present year (bayesLife stops when there are more such years
    /// than the prediction projects, because it weights them by a vector as long as the
    /// projection).
    #[serde(default, skip_serializing_if = "is_false")]
    pub impute_male_beyond_projection: bool,
    /// bayesLife #12: the added populations take their world parameters from every chain.
    #[serde(default, skip_serializing_if = "is_false")]
    pub extra_from_all_chains: bool,
    /// bayesTFR #15: Raftery-Lewis skips the parameters that are constant in a chain and reports
    /// chains too short for it.
    #[serde(default, skip_serializing_if = "is_false")]
    pub raftery_skip_constant: bool,
    /// MortCast #6: a_x from the last year of the rates (MortCast's default is the mean over
    /// every year).
    #[serde(default, skip_serializing_if = "is_false")]
    pub mortcast_ax_last: bool,
    /// MortCast #7: what happens to a target e0 the schedule cannot reach (MortCast: the
    /// schedule at the bound, silently).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mortcast_unreachable: Option<Unreachable>,
}

fn is_false(b: &bool) -> bool {
    !*b
}

/// The lower bound of `lower_bound`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Bound {
    pub value: f64,
    pub max_tries: usize,
}

/// `mortcast_unreachable`'s values other than MortCast's own.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Unreachable {
    /// MortCast's schedules, and every target not met reported.
    Report,
    /// Stop with an error.
    Error,
}

/// A fix that could not be set.
#[derive(Debug, thiserror::Error, PartialEq)]
pub enum FixError {
    #[error("unknown fix '{0}' (lifex's fixes: {names}; see docs/fidelity.md)", names = NAMES.join(", "))]
    Unknown(String),
    #[error("fix {name}: {msg}")]
    Value { name: String, msg: String },
    #[error("unknown profile '{0}' (lifex's only profile is mdmx)")]
    Profile(String),
    #[error("the fix {name} does nothing in `lifex {command}`; give it to {acts}")]
    NotHere {
        name: String,
        command: String,
        acts: String,
    },
}

impl Fixes {
    /// MDMx's set (`--profile mdmx`): the lower bound at 0 with 50 tries, MDMx's gap-patch rule,
    /// bayesLife's annual equation 2 sigma when it cannot be estimated, and a_x from the last year
    /// of the rates in MortCast.  MDMx samples the added populations as bayesLife does, reports
    /// Raftery-Lewis's failures as notes, and leaves MortCast's unreachable targets to MortCast.
    pub fn mdmx() -> Self {
        Fixes {
            lower_bound: Some(Bound {
                value: 0.0,
                max_tries: 50,
            }),
            gap_ref_year: Some(RefYear::Mdmx),
            gap_min_e0d75: Some(MinE0d75::Mdmx),
            gap_eq2_sigma_fallback: Some(BAYESLIFE_EQ2_SIGMA),
            mortcast_ax_last: true,
            ..Default::default()
        }
    }

    /// A profile by name.
    pub fn profile(name: &str) -> Result<Self, FixError> {
        match name {
            "mdmx" => Ok(Self::mdmx()),
            other => Err(FixError::Profile(other.to_string())),
        }
    }

    /// Sets one fix from `NAME[=VALUE]`, as `--fix` takes it.
    pub fn set_arg(&mut self, arg: &str) -> Result<(), FixError> {
        match arg.split_once('=') {
            Some((n, v)) => self.set(n.trim(), Some(v.trim())),
            None => self.set(arg.trim(), None),
        }
    }

    /// Sets one fix by name; `None` is the fix's own default value (a name alone on the command
    /// line).  `off` (or `false`) turns a fix off.
    pub fn set(&mut self, name: &str, value: Option<&str>) -> Result<(), FixError> {
        let bad = |msg: &str| FixError::Value {
            name: name.to_string(),
            msg: msg.to_string(),
        };
        let off = matches!(value, Some("off") | Some("false") | Some("none"));
        match name {
            "lower_bound" => {
                self.lower_bound = if off {
                    None
                } else {
                    let v = value.unwrap_or("0");
                    let (val, tries) = match v.split_once(':') {
                        Some((a, b)) => (a, Some(b)),
                        None => (v, None),
                    };
                    let value: f64 = val.parse().map_err(|_| {
                        bad("give the bound as VALUE or VALUE:MAX_TRIES, e.g. 0:50")
                    })?;
                    let max_tries = match tries {
                        Some(t) => t
                            .parse()
                            .map_err(|_| bad("MAX_TRIES must be a whole number"))?,
                        None => 50,
                    };
                    if !value.is_finite() || max_tries == 0 {
                        return Err(bad("the bound must be finite and MAX_TRIES at least 1"));
                    }
                    Some(Bound { value, max_tries })
                };
            }
            "gap_ref_year" => {
                self.gap_ref_year = match value {
                    _ if off => None,
                    None | Some("mdmx") => Some(RefYear::Mdmx),
                    Some(y) => Some(RefYear::Year(
                        y.parse().map_err(|_| bad("give a year or 'mdmx'"))?,
                    )),
                };
            }
            "gap_min_e0d75" => {
                self.gap_min_e0d75 = match value {
                    _ if off => None,
                    None | Some("mdmx") => Some(MinE0d75::Mdmx),
                    Some(n) => {
                        Some(MinE0d75::Count(n.parse().map_err(|_| {
                            bad("give a number of population-years or 'mdmx'")
                        })?))
                    }
                };
            }
            "gap_eq2_sigma_fallback" => {
                self.gap_eq2_sigma_fallback = match value {
                    _ if off => None,
                    None | Some("bayeslife") => Some(BAYESLIFE_EQ2_SIGMA),
                    Some(s) => {
                        let v: f64 = s.parse().map_err(|_| bad("give a positive number"))?;
                        if !(v.is_finite() && v > 0.0) {
                            return Err(bad("give a positive number"));
                        }
                        Some(v)
                    }
                };
            }
            "stop_negative_e0" => self.stop_negative_e0 = parse_bool(value, &bad)?,
            "impute_male_beyond_projection" => {
                self.impute_male_beyond_projection = parse_bool(value, &bad)?
            }
            "extra_from_all_chains" => self.extra_from_all_chains = parse_bool(value, &bad)?,
            "raftery_skip_constant" => self.raftery_skip_constant = parse_bool(value, &bad)?,
            "mortcast_ax" => {
                self.mortcast_ax_last = match value {
                    None | Some("last") => true,
                    Some("mean") | Some("all") => false,
                    _ if off => false,
                    _ => return Err(bad("give 'last' or 'mean'")),
                };
            }
            "mortcast_unreachable" => {
                self.mortcast_unreachable = match value {
                    Some("ceiling") => None,
                    _ if off => None,
                    None | Some("report") => Some(Unreachable::Report),
                    Some("error") => Some(Unreachable::Error),
                    _ => return Err(bad("give 'ceiling', 'report' or 'error'")),
                };
            }
            other => return Err(FixError::Unknown(other.to_string())),
        }
        Ok(())
    }

    /// Sets the fixes of a TOML `[fixes]` table.
    pub fn set_table(&mut self, table: &toml::Table) -> Result<(), FixError> {
        for (name, value) in table {
            let v = match value {
                toml::Value::String(s) => Some(s.clone()),
                toml::Value::Integer(i) => Some(i.to_string()),
                toml::Value::Float(f) => Some(f.to_string()),
                toml::Value::Boolean(true) => None,
                toml::Value::Boolean(false) => Some("off".to_string()),
                toml::Value::Table(t) if name == "lower_bound" => {
                    let get = |k: &str| match t.get(k) {
                        Some(toml::Value::Integer(i)) => Some(i.to_string()),
                        Some(toml::Value::Float(f)) => Some(f.to_string()),
                        _ => None,
                    };
                    for k in t.keys() {
                        if k != "value" && k != "max_tries" {
                            return Err(FixError::Value {
                                name: name.clone(),
                                msg: format!("unknown key '{k}' (keys: value, max_tries)"),
                            });
                        }
                    }
                    let value = get("value").ok_or_else(|| FixError::Value {
                        name: name.clone(),
                        msg: "a table needs 'value' (and optionally 'max_tries')".into(),
                    })?;
                    Some(match get("max_tries") {
                        Some(t) => format!("{value}:{t}"),
                        None => value,
                    })
                }
                _ => {
                    return Err(FixError::Value {
                        name: name.clone(),
                        msg: "unsupported value".into(),
                    });
                }
            };
            self.set(name, v.as_deref())?;
        }
        Ok(())
    }

    /// The fixes in force, one line each, for messages and the manifest.
    pub fn describe(&self) -> Vec<String> {
        let mut out = Vec::new();
        if let Some(b) = self.lower_bound {
            out.push(format!(
                "lower_bound={}:{} (bayesLife #9)",
                b.value, b.max_tries
            ));
        }
        if self.stop_negative_e0 {
            out.push("stop_negative_e0 (bayesLife #9)".into());
        }
        match self.gap_ref_year {
            Some(RefYear::Year(y)) => out.push(format!("gap_ref_year={y} (bayesLife #10)")),
            Some(RefYear::Mdmx) => out.push("gap_ref_year=mdmx (bayesLife #10)".into()),
            None => {}
        }
        match self.gap_min_e0d75 {
            Some(MinE0d75::Count(n)) => out.push(format!("gap_min_e0d75={n} (bayesLife #11)")),
            Some(MinE0d75::Mdmx) => out.push("gap_min_e0d75=mdmx (bayesLife #11)".into()),
            None => {}
        }
        if let Some(s) = self.gap_eq2_sigma_fallback {
            out.push(format!("gap_eq2_sigma_fallback={s} (bayesLife #11)"));
        }
        if self.impute_male_beyond_projection {
            out.push("impute_male_beyond_projection (bayesLife, not reported)".into());
        }
        if self.extra_from_all_chains {
            out.push("extra_from_all_chains (bayesLife #12)".into());
        }
        if self.raftery_skip_constant {
            out.push("raftery_skip_constant (bayesTFR #15)".into());
        }
        if self.mortcast_ax_last {
            out.push("mortcast_ax=last (MortCast #6)".into());
        }
        match self.mortcast_unreachable {
            Some(Unreachable::Report) => {
                out.push("mortcast_unreachable=report (MortCast #7)".into())
            }
            Some(Unreachable::Error) => out.push("mortcast_unreachable=error (MortCast #7)".into()),
            None => {}
        }
        out
    }

    pub fn is_empty(&self) -> bool {
        self == &Fixes::default()
    }

    /// The trajectories' lower bound.
    pub fn bound(&self) -> Option<LowerBound> {
        self.lower_bound.map(|b| LowerBound {
            lower: b.value,
            max_tries: b.max_tries,
        })
    }

    /// The female trajectories' settings with these fixes (`constant_variance` is the run's,
    /// which the projection reads from the prepared data).
    pub fn trajectory_settings(&self, p1: f64, p2: f64) -> TrajectorySettings {
        TrajectorySettings {
            lower_bound: self.bound(),
            stop_negative_e0: self.stop_negative_e0,
            ..TrajectorySettings::new(p1, p2)
        }
    }

    /// The gap model's options: bayesLife's settings (`max_e0_eq1`, `max_e0_eq1_pred`, `gap_lim`)
    /// with the fixes in force.  `female` is the run's female e0 file, which MDMx's rule reads.
    pub fn gap_options(
        &self,
        female: &lifex_core::data::E0Table,
        max_e0_eq1: f64,
        max_e0_eq1_pred: f64,
        gap_lim: [f64; 2],
    ) -> GapOptions {
        let rule = mdmx_rule(female);
        let ref_year = match self.gap_ref_year {
            None => 1953,
            Some(RefYear::Year(y)) => y,
            Some(RefYear::Mdmx) => rule.unwrap_or(1953),
        };
        let min_n_e0d75 = match self.gap_min_e0d75 {
            None => None,
            Some(MinE0d75::Count(n)) => Some(n),
            Some(MinE0d75::Mdmx) => rule.map(|_| 10),
        };
        GapOptions {
            max_e0_eq1,
            max_e0_eq1_pred,
            gap_lim,
            ref_year,
            min_n_e0d75,
            eq2_sigma_fallback: self.gap_eq2_sigma_fallback,
            impute_male_beyond_projection: self.impute_male_beyond_projection,
        }
    }

    /// MortCast's a_x.
    pub fn ax_index(&self) -> AxIndex {
        if self.mortcast_ax_last {
            AxIndex::Last
        } else {
            AxIndex::All
        }
    }

    /// MortCast's handling of an unreachable target.
    pub fn unreachable(&self) -> UnreachableTarget {
        match self.mortcast_unreachable {
            None => UnreachableTarget::Ceiling,
            Some(Unreachable::Report) => UnreachableTarget::Report,
            Some(Unreachable::Error) => UnreachableTarget::Error,
        }
    }
}

fn parse_bool(value: Option<&str>, bad: &dyn Fn(&str) -> FixError) -> Result<bool, FixError> {
    match value {
        None | Some("true") | Some("on") | Some("yes") => Ok(true),
        Some("false") | Some("off") | Some("no") | Some("none") => Ok(false),
        _ => Err(bad("give true or false")),
    }
}

/// MDMx's gap-patch rule (`R/bayeslife_forecast.R`, BL-19): when bayesLife's covariate year,
/// max(1953, the file's first year), is observed in fewer than half of the file's populations,
/// the latest first observed year of the file's populations; `None` when it does not apply.
pub fn mdmx_rule(table: &lifex_core::data::E0Table) -> Option<i32> {
    let bl_year = table.years.first().map_or(1953, |&y| y.max(1953));
    let share = match table.years.iter().position(|&y| y == bl_year) {
        Some(j) if !table.values.is_empty() => {
            let seen = table.values.iter().filter(|v| !v[j].is_nan()).count();
            seen as f64 / table.values.len() as f64
        }
        _ => 0.0,
    };
    if share < 0.5 {
        Some(
            table
                .values
                .iter()
                .map(|v| table.years[v.iter().position(|x| !x.is_nan()).unwrap_or(0)])
                .max()
                .unwrap_or(1953),
        )
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixes_parse_and_describe() {
        let mut f = Fixes::default();
        assert!(f.is_empty());
        f.set_arg("lower_bound=20:10").unwrap();
        assert_eq!(
            f.lower_bound,
            Some(Bound {
                value: 20.0,
                max_tries: 10
            })
        );
        f.set_arg("lower_bound").unwrap();
        assert_eq!(f.bound().unwrap().lower, 0.0);
        assert_eq!(f.bound().unwrap().max_tries, 50);
        f.set_arg("gap_ref_year=1960").unwrap();
        assert_eq!(f.gap_ref_year, Some(RefYear::Year(1960)));
        f.set_arg("gap_eq2_sigma_fallback").unwrap();
        assert_eq!(f.gap_eq2_sigma_fallback, Some(BAYESLIFE_EQ2_SIGMA));
        f.set_arg("mortcast_unreachable=error").unwrap();
        assert_eq!(f.unreachable(), UnreachableTarget::Error);
        f.set_arg("lower_bound=off").unwrap();
        assert_eq!(f.lower_bound, None);
        assert!(!f.stop_negative_e0 && !f.trajectory_settings(9.0, 9.0).stop_negative_e0);
        f.set_arg("stop_negative_e0").unwrap();
        assert!(f.stop_negative_e0 && f.trajectory_settings(9.0, 9.0).stop_negative_e0);
        assert!(
            f.describe()
                .contains(&"stop_negative_e0 (bayesLife #9)".to_string())
        );
        f.set_arg("stop_negative_e0=false").unwrap();
        assert!(!f.stop_negative_e0);
        let mut g = Fixes::default();
        let opts = |g: &Fixes| g.gap_options(&tiny_table(), 83.0, 86.0, [0.0, 18.0]);
        assert!(!opts(&g).impute_male_beyond_projection);
        g.set_arg("impute_male_beyond_projection").unwrap();
        assert!(g.impute_male_beyond_projection && opts(&g).impute_male_beyond_projection);
        assert_eq!(
            g.describe(),
            ["impute_male_beyond_projection (bayesLife, not reported)"]
        );
        g.set_arg("impute_male_beyond_projection=off").unwrap();
        assert!(g.is_empty());
        assert!(matches!(f.set_arg("lower_bnd"), Err(FixError::Unknown(_))));
        assert!(matches!(
            f.set_arg("gap_ref_year=soon"),
            Err(FixError::Value { .. })
        ));
        assert_eq!(f.describe().len(), 3);
    }

    fn tiny_table() -> lifex_core::data::E0Table {
        lifex_core::data::E0Table {
            codes: vec![1],
            names: vec!["a".into()],
            include_codes: vec![2],
            last_observed: vec![None],
            years: vec![1953, 1954],
            values: vec![vec![60.0, 61.0]],
        }
    }

    #[test]
    fn each_command_takes_the_fixes_that_act_there() {
        // every fix acts in some command
        for n in NAMES {
            assert!(!commands(n).is_empty(), "{n}");
        }
        let args = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        check_for("predict", &args(&["lower_bound=0:5", "gap_ref_year=1960"])).unwrap();
        check_for("gap predict", &args(&["impute_male_beyond_projection"])).unwrap();
        check_for("extra", &args(&["extra_from_all_chains"])).unwrap();
        check_for("diagnose", &args(&["raftery_skip_constant"])).unwrap();
        check_for("mortcast", &args(&["mortcast_ax=last"])).unwrap();
        let e = check_for("diagnose", &args(&["lower_bound"])).unwrap_err();
        assert_eq!(
            e.to_string(),
            "the fix lower_bound does nothing in `lifex diagnose`; give it to `lifex predict`, or \
             to `lifex fit` or `lifex run`, where it stays in force for the run's later commands"
        );
        let e = check_for("predict", &args(&["mortcast_ax"])).unwrap_err();
        assert_eq!(
            e.to_string(),
            "the fix mortcast_ax does nothing in `lifex predict`; give it to `lifex mortcast`"
        );
        assert!(matches!(
            check_for("gap estimate", &args(&["impute_male_beyond_projection"])),
            Err(FixError::NotHere { .. })
        ));
        assert!(matches!(
            check_for("extra", &args(&["lower_bnd"])),
            Err(FixError::Unknown(_))
        ));
    }

    #[test]
    fn mdmx_profile_matches_run_job() {
        let f = Fixes::mdmx();
        // data ending before 1953: MDMx's patch, as `run-job` applies it
        let t = lifex_core::data::E0Table {
            codes: vec![1, 2],
            names: vec!["a".into(), "b".into()],
            include_codes: vec![2, 2],
            last_observed: vec![None, None],
            years: vec![1900, 1901, 1902],
            values: vec![vec![50.0, 51.0, 52.0], vec![f64::NAN, 50.0, 51.0]],
        };
        let g = f.gap_options(&t, 83.0, 86.0, [0.0, 18.0]);
        let j = crate::job::mdmx_gap_options(&t);
        assert_eq!(g, j);
        let faithful = Fixes::default().gap_options(&t, 83.0, 86.0, [0.0, 18.0]);
        assert_eq!(faithful, GapOptions::default());
    }

    #[test]
    fn fixes_from_toml() {
        let t: toml::Table = toml::from_str(
            "lower_bound = { value = 0, max_tries = 25 }\nextra_from_all_chains = true\nmortcast_ax = \"last\"\ngap_min_e0d75 = 12\nstop_negative_e0 = true\nimpute_male_beyond_projection = true\n",
        )
        .unwrap();
        let mut f = Fixes::default();
        f.set_table(&t).unwrap();
        assert_eq!(f.lower_bound.unwrap().max_tries, 25);
        assert!(f.stop_negative_e0 && f.impute_male_beyond_projection);
        assert!(f.extra_from_all_chains && f.mortcast_ax_last);
        assert_eq!(f.gap_min_e0d75, Some(MinE0d75::Count(12)));
        let bad: toml::Table = toml::from_str("lower_bound = { val = 0 }").unwrap();
        assert!(Fixes::default().set_table(&bad).is_err());
    }
}
