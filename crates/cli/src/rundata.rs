//! A run's data, rebuilt from its inputs as every command needs them: the female e0 file with
//! bayesLife's include codes, the options and per-country bounds, the world fit's prepared data,
//! and the populations each `extra` step added or processed again.
//!
//! The preparation is deterministic, so rebuilding it from the run's copies of its inputs gives
//! the data the chains were sampled from; the manifest's SHA-256 guards the copies.

use crate::input;
use crate::runfolder::{ExtraStep, Manifest, RunDir};
use lifex_core::data::{DataSettings, E0Table, Prepared, prepare_data};
use lifex_core::options::{CountryOverwrite, Options, merge_overwrites};
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// What a population is in the run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// include code 2: in the world fit's estimation
    Estimation,
    /// include code 1: sampled with the world fit, not in the estimation
    Prediction,
    /// added by `extra` (run.e0.mcmc.extra), or processed again by it
    Extra,
}

impl Role {
    pub fn name(self) -> &'static str {
        match self {
            Role::Estimation => "estimation",
            Role::Prediction => "prediction",
            Role::Extra => "extra",
        }
    }
}

/// A run's data.
pub struct RunData {
    /// The female e0 file, include code 3 resolved.
    pub female: E0Table,
    /// The countries of the file with include code 3.
    pub hiv: Vec<i64>,
    /// The world fit's options (with its country overwrites).
    pub opts: Options,
    /// The world fit's prepared data.
    pub main: Prepared,
    /// With every population the extra steps added or processed again.
    pub full: Prepared,
    pub roles: Vec<Role>,
    /// The options with every extra step's overwrites merged.
    pub opts_full: Options,
}

pub fn read_overwrites(path: Option<&Path>) -> Res<Vec<CountryOverwrite>> {
    Ok(match path {
        Some(p) => lifex_io::read_country_overwrites(p)?,
        None => Vec::new(),
    })
}

/// Reads the female e0 file of a run, its include codes checked and resolved.
pub fn read_female(
    path: &Path,
    format: Option<input::Format>,
    include_hiv: bool,
) -> Res<(E0Table, Vec<i64>)> {
    let (t, _) = input::read_e0(path, format)?;
    input::check_include_codes(&t, path)?;
    Ok(input::resolve_include_codes(&t, include_hiv))
}

/// Reads and prepares a run's inputs from where the settings say they are, as [`load`] will from
/// the run's copies: the female data, the bounds, the supplemental data, and the male data's
/// coverage of the run's populations.
pub fn check_inputs(s: &crate::config::Settings) -> Res<()> {
    let d = &s.data;
    let (female, _) = read_female(&d.female, d.format, d.include_hiv_countries)?;
    let opts = s.options(read_overwrites(d.country_overwrites.as_deref())?)?;
    let suppl = match &d.supplemental {
        Some(p) => Some(input::read_e0(p, None)?.0),
        None => None,
    };
    let ds = DataSettings {
        start_year: d.start_year,
        present_year: d.present_year,
        constant_variance: d.constant_variance,
        supplemental: suppl.as_ref(),
    };
    let main =
        prepare_data(&female, &ds, &opts).map_err(|e| format!("{}: {e}", d.female.display()))?;
    if let Some(m) = &d.male {
        let (male, _) = input::read_e0(m, None)?;
        lifex_core::data::align(&male, &main).map_err(|e| format!("{}: {e}", m.display()))?;
    }
    Ok(())
}

/// The run's data settings.
fn data_settings<'a>(m: &Manifest, supplemental: Option<&'a E0Table>) -> DataSettings<'a> {
    let d = &m.settings.data;
    DataSettings {
        start_year: d.start_year,
        present_year: d.present_year,
        constant_variance: d.constant_variance,
        supplemental,
    }
}

/// Rebuilds a run's data from its inputs.
pub fn load(run: &RunDir, m: &Manifest) -> Res<RunData> {
    let d = &m.settings.data;
    let (female, hiv) = read_female(&run.input(m, "female")?, d.format, d.include_hiv_countries)?;
    let ow = match m.inputs.contains_key("country_overwrites") {
        true => read_overwrites(Some(&run.input(m, "country_overwrites")?))?,
        false => Vec::new(),
    };
    let opts = m.settings.options(ow)?;
    let suppl = match m.inputs.contains_key("supplemental") {
        true => Some(input::read_e0(&run.input(m, "supplemental")?, None)?.0),
        false => None,
    };
    let main = prepare_data(&female, &data_settings(m, suppl.as_ref()), &opts)?;
    let mut roles: Vec<Role> = (0..main.n_countries())
        .map(|i| {
            if i < main.n_estimation {
                Role::Estimation
            } else {
                Role::Prediction
            }
        })
        .collect();
    let mut full = main.clone();
    let mut opts_full = opts.clone();
    for step in &m.extra_steps {
        let (table, _) = input::read_e0(&run.input(m, &step.e0)?, Some(step.format))?;
        let new_ow = match &step.country_overwrites {
            Some(role) => read_overwrites(Some(&run.input(m, role)?))?,
            None => Vec::new(),
        };
        opts_full.country_overwrites = merge_overwrites(&opts_full.country_overwrites, &new_ow);
        let c = compose_extra(&mut full, &table, &data_settings(m, None), &opts_full)?;
        for &i in c.replace.iter().chain(&c.new) {
            if i < roles.len() {
                roles[i] = Role::Extra;
            } else {
                roles.push(Role::Extra);
            }
        }
        if c.codes_replaced() != step.replaced || c.codes_added(&full) != step.added {
            return Err("the run's extra step no longer gives the populations it recorded".into());
        }
    }
    Ok(RunData {
        female,
        hiv,
        opts,
        main,
        full,
        roles,
        opts_full,
    })
}

/// The populations one extra step processes: indices into the run's data.
pub struct Composed {
    /// already in the run, processed again (in the run's order)
    pub replace: Vec<usize>,
    /// appended (in the file's order)
    pub new: Vec<usize>,
    /// in the file but in the estimation, so left alone (bayesLife says so)
    pub skipped: Vec<i64>,
    replaced_codes: Vec<i64>,
}

impl Composed {
    pub fn codes_replaced(&self) -> Vec<i64> {
        self.replaced_codes.clone()
    }
    pub fn codes_added(&self, full: &Prepared) -> Vec<i64> {
        self.new.iter().map(|&i| full.codes[i]).collect()
    }
}

/// `run.e0.mcmc.extra(my.e0.file = table)` on a run's data (bayesTFR's `.extra.matrix.regions`
/// and bayesLife's `e0.mcmc.meta.ini.extra`): with a user's file every row counts as "replaced",
/// so every population of the file that is not in the estimation is processed: those already in
/// the run get the file's data and are sampled again, the others are appended in file order.
/// Each gets its bounds under `opts` (the run's overwrites merged with the step's).  The file's
/// include codes are not read.
pub fn compose_extra(
    full: &mut Prepared,
    table: &E0Table,
    settings: &DataSettings,
    opts: &Options,
) -> Res<Composed> {
    let est = &full.codes[..full.n_estimation];
    let mut sub = E0Table {
        years: table.years.clone(),
        ..Default::default()
    };
    let mut skipped = Vec::new();
    for (i, code) in table.codes.iter().enumerate() {
        if est.contains(code) {
            skipped.push(*code);
            continue;
        }
        sub.codes.push(*code);
        sub.names.push(table.names[i].clone());
        sub.include_codes.push(2);
        sub.last_observed.push(table.last_observed[i]);
        sub.values.push(table.values[i].clone());
    }
    let mut out = Composed {
        replace: Vec::new(),
        new: Vec::new(),
        skipped,
        replaced_codes: Vec::new(),
    };
    if sub.codes.is_empty() {
        return Ok(out);
    }
    let ex = prepare_data(&sub, settings, opts)?;
    if ex.years != full.years {
        return Err(format!(
            "the extra file's years {}-{} within the run's window differ from the run's {}-{}; \
             give the extra populations a file with the run's year columns",
            ex.years[0],
            ex.years[ex.years.len() - 1],
            full.years[0],
            full.years[full.years.len() - 1]
        )
        .into());
    }
    for k in 0..ex.n_countries() {
        let code = ex.codes[k];
        match full.codes.iter().position(|&c| c == code) {
            Some(j) => {
                full.names[j] = ex.names[k].clone();
                full.e0[j] = ex.e0[k].clone();
                full.observed[j] = ex.observed[k].clone();
                full.data[j] = ex.data[k].clone();
                full.bounds[j] = ex.bounds[k];
                out.replace.push(j);
            }
            None => {
                full.codes.push(code);
                full.names.push(ex.names[k].clone());
                full.e0.push(ex.e0[k].clone());
                full.observed.push(ex.observed[k].clone());
                full.data.push(ex.data[k].clone());
                full.bounds.push(ex.bounds[k]);
                out.new.push(full.codes.len() - 1);
            }
        }
    }
    out.replace.sort_unstable();
    out.replaced_codes = out.replace.iter().map(|&i| full.codes[i]).collect();
    Ok(out)
}

/// Writes `populations.csv`: the populations in the model's order, with their include code in
/// the file, their role and their years of data.
pub fn write_populations(run: &RunDir, d: &RunData, table_codes: &E0Table) -> Res<()> {
    use std::io::Write;
    let mut f = std::io::BufWriter::new(std::fs::File::create(run.file("populations.csv"))?);
    writeln!(
        f,
        "index,country_code,name,role,include_code,first_year,last_year,gains"
    )?;
    for (i, code) in d.full.codes.iter().enumerate() {
        let incl = table_codes
            .codes
            .iter()
            .position(|c| c == code)
            .map(|j| table_codes.include_codes[j].to_string())
            .unwrap_or_else(|| "NA".into());
        let obs = &d.full.observed[i];
        writeln!(
            f,
            "{},{code},{},{},{incl},{},{},{}",
            i + 1,
            csv_text(&d.full.names[i]),
            d.roles[i].name(),
            d.full.years[obs[0]],
            d.full.years[obs[obs.len() - 1]],
            d.full.data[i].len()
        )?;
    }
    f.flush()?;
    Ok(())
}

/// Writes `prepared.csv`: each population's gains as bayesLife's preparation leaves them
/// (`get.DLdata.for.estimation`): the year a gain starts from, its level, the gain, the spread, and
/// whether it comes from the supplemental data.
pub fn write_prepared(run: &RunDir, p: &Prepared) -> Res<()> {
    use std::io::Write;
    let mut f = std::io::BufWriter::new(std::fs::File::create(run.file("prepared.csv"))?);
    writeln!(f, "country_code,year,e0,gain,spread,supplemental")?;
    for (j, code) in p.codes.iter().enumerate() {
        let d = &p.data[j];
        let n_suppl = p.supplemental.as_ref().map_or(0, |s| s.n_gains[j]);
        for t in 0..d.len() {
            let suppl = t >= d.len() - n_suppl;
            writeln!(
                f,
                "{code},{},{},{},{},{}",
                d.years[t],
                crate::runfolder::num(d.e0[t]),
                crate::runfolder::num(d.dct[t]),
                crate::runfolder::num(d.loess[t]),
                if suppl { "TRUE" } else { "FALSE" }
            )?;
        }
    }
    f.flush()?;
    Ok(())
}

/// A text field for CSV, quoted when it needs to be.
pub fn csv_text(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// The record of an extra step, for the manifest.
#[allow(clippy::too_many_arguments)]
pub fn extra_step_record(
    e0_role: &str,
    format: input::Format,
    ow_role: Option<String>,
    burnin: u64,
    thin: u64,
    seed: u64,
    c: &Composed,
    full: &Prepared,
) -> ExtraStep {
    ExtraStep {
        e0: e0_role.to_string(),
        format,
        country_overwrites: ow_role,
        burnin,
        thin,
        seed,
        replaced: c.codes_replaced(),
        added: c.codes_added(full),
    }
}
