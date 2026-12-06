//! The lifex command-line program.  `lifex --help` lists the commands; `docs/guide.md` explains
//! them.

use clap::{Args, Parser, Subcommand, ValueEnum};
use lifex_cli::dev::{self, KernelArg, kernel, kernel_name};
use lifex_cli::{check, config, extra_cmd, fit, input, job, mortcast_cmd, predict, run, version};
use lifex_core::geweke::{GewekeConfig, PriorMode};
use lifex_core::mcmc::{ChainOutput, Model, State, SweepConfig, initial_state, run_chain};
use lifex_core::options::Options;
use rayon::prelude::*;
use std::fs::File;
use std::io::Write;
use std::path::PathBuf;
use std::process::ExitCode;

const DEV_HELP: &str = "\
MDMx and development commands (see docs/guide.md):
  run-job          One of MDMx's bayesLife runs, from MDMx's settings.json
  forecast-from-r  MDMx's final forecast from R bayesLife's stored chains
  replay           One chain with R's generators, compared with R's chain
  check-prepared   lifex's data preparation against bayesLife's, bit for bit
  prepare          The prepared data of an e0 file
  mcmc             Chains without a run folder (benchmarks)
  geweke           Geweke's joint-distribution test of the sampler";

#[derive(Parser)]
#[command(
    name = "lifex",
    version = version::VERSION,
    long_version = version::LONG_VERSION,
    about = "lifex: bayesLife 5.3-1's annual e0 model, its gap model and MortCast's mortcast(), \
             ported to Rust (not bayesLife; not endorsed by its authors)",
    after_help = DEV_HELP
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

/// `predict`'s fixes.
#[derive(Args, Clone, Default)]
struct PredictFix {
    /// A fix for this prediction, NAME[=VALUE]; repeatable: lower_bound, stop_negative_e0,
    /// gap_ref_year, gap_min_e0d75, gap_eq2_sigma_fallback, impute_male_beyond_projection.  The
    /// fixes given to fit or run are in force already (docs/guide.md, section 9).
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    fixes: Vec<String>,
}

/// `gap estimate`'s fixes.
#[derive(Args, Clone, Default)]
struct GapEstimateFix {
    /// A fix for this step, NAME[=VALUE]; repeatable: gap_ref_year, gap_min_e0d75,
    /// gap_eq2_sigma_fallback.  The fixes given to fit or run are in force already.
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    fixes: Vec<String>,
}

/// `gap predict`'s fixes.
#[derive(Args, Clone, Default)]
struct GapPredictFix {
    /// A fix for this step, NAME[=VALUE]; repeatable: gap_ref_year, gap_min_e0d75,
    /// gap_eq2_sigma_fallback (when gap.csv must be estimated first),
    /// impute_male_beyond_projection.  The fixes given to fit or run are in force already.
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    fixes: Vec<String>,
}

/// `diagnose`'s fixes.
#[derive(Args, Clone, Default)]
struct DiagnoseFix {
    /// A fix for this diagnosis: raftery_skip_constant.  The fixes given to fit or run are in
    /// force already.
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    fixes: Vec<String>,
}

/// `extra`'s fixes.
#[derive(Args, Clone, Default)]
struct ExtraFix {
    /// A fix for this step: extra_from_all_chains.  The fixes given to fit or run are in force
    /// already.
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    fixes: Vec<String>,
}

/// `run` and `fit`.
#[derive(Args)]
struct RunArgs {
    /// The run's settings (TOML; see docs/guide.md).
    #[arg(long)]
    config: PathBuf,
    /// The run folder (default: [output] dir, else lifex.output beside the TOML file).
    #[arg(long)]
    out: Option<PathBuf>,
    /// Replace an existing lifex run folder.
    #[arg(long)]
    replace: bool,
    /// Threads (the results do not depend on them).
    #[arg(long)]
    threads: Option<usize>,
    /// A set of fixes (mdmx: the set MDMx uses; see docs/fidelity.md).
    #[arg(long)]
    profile: Option<String>,
    /// A fix, NAME[=VALUE]; repeatable: any of lifex's fixes, in force for this command and the
    /// run's later ones (docs/guide.md, section 9; mortcast_ax and mortcast_unreachable act in
    /// `lifex mortcast` only).
    #[arg(long = "fix", value_name = "NAME[=VALUE]")]
    fixes: Vec<String>,
}

#[derive(Clone, Copy, ValueEnum)]
enum FormatArg {
    Wide,
    Long,
}

impl FormatArg {
    fn format(self) -> input::Format {
        match self {
            FormatArg::Wide => input::Format::Wide,
            FormatArg::Long => input::Format::Long,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum SumLimits {
    /// bayesLife's [30, 86]
    Bayeslife,
    /// [0, 400], which never binds
    Wide,
}

#[derive(Clone, Copy, ValueEnum)]
enum PriorArg {
    Joint,
    PerCountry,
}

#[derive(Subcommand)]
enum GapCmd {
    /// e0.jmale.estimate: the gap model's estimates, written to gap.csv.
    Estimate {
        /// The run folder (made by fit or run).
        #[arg(long)]
        run: PathBuf,
        #[command(flatten)]
        fix: GapEstimateFix,
    },
    /// e0.jmale.predict: male e0 from the stored female trajectories (predict --trajectories).
    Predict {
        /// The run folder (made by fit or run).
        #[arg(long)]
        run: PathBuf,
        /// Seed (default: the run's).
        #[arg(long)]
        seed: Option<u64>,
        #[command(flatten)]
        fix: GapPredictFix,
    },
}

#[derive(Subcommand)]
enum Cmd {
    /// A whole run from a TOML file: fit, added populations, diagnosis, predictions.
    Run(RunArgs),
    /// run.e0.mcmc: create a run folder and run the chains (with the convergence rule, if set).
    Fit(RunArgs),
    /// continue.e0.mcmc: more iterations on every chain of a run.
    Continue {
        /// The run folder (made by fit or run).
        #[arg(long)]
        run: PathBuf,
        /// Iterations to add, or auto (bayesLife's iter = "auto").
        #[arg(long)]
        iter: fit::ContinueIter,
        /// Threads (the results do not depend on them).
        #[arg(long)]
        threads: Option<usize>,
    },
    /// run.e0.mcmc.extra: populations added after the world fit.
    Extra {
        /// The run folder (made by fit or run).
        #[arg(long)]
        run: PathBuf,
        /// The e0 file (default: the run's female file).
        #[arg(long)]
        e0: Option<PathBuf>,
        /// The file's layout (default: detected from its header).
        #[arg(long, value_enum)]
        format: Option<FormatArg>,
        /// Countries asked for, comma-separated (checked to be in the file; with a file
        /// bayesLife processes every population of it that is not in the estimation).
        #[arg(long, value_delimiter = ',')]
        countries: Vec<i64>,
        /// Burn-in, in iterations, before the world draws are picked (bayesLife's default 0).
        #[arg(long, default_value_t = 0)]
        burnin: u64,
        /// Thinning of the world draws picked (bayesLife's default 1).
        #[arg(long, default_value_t = 1)]
        thin: u64,
        /// Per-country bounds for the added populations (bayesLife's country.overwrites).
        #[arg(long)]
        country_overwrites: Option<PathBuf>,
        /// Seed (default: the run's, plus the number of earlier extra steps).
        #[arg(long)]
        seed: Option<u64>,
        /// Threads (the results do not depend on them).
        #[arg(long)]
        threads: Option<usize>,
        #[command(flatten)]
        fix: ExtraFix,
    },
    /// e0.predict: female e0 trajectories and, with male data, male e0 through the gap model.
    Predict {
        /// The run folder (made by fit or run).
        #[arg(long)]
        run: PathBuf,
        /// The last year projected (default: [predict] end_year, bayesLife's 2100).
        #[arg(long)]
        end_year: Option<i32>,
        /// Burn-in, in iterations of each chain (default: [predict] burnin, bayesLife's 10000).
        #[arg(long)]
        burnin: Option<u64>,
        /// Trajectories (default: [predict] nr_traj, else the smaller of the stored draws after
        /// burn-in and 2000).
        #[arg(long)]
        nr_traj: Option<usize>,
        /// Seed (default: [predict] seed, else the run's).
        #[arg(long)]
        seed: Option<u64>,
        /// No male projection (bayesLife's predict.jmale = FALSE).
        #[arg(long)]
        no_male: bool,
        /// Write every trajectory (trajectories.csv.gz).
        #[arg(long)]
        trajectories: bool,
        /// Replace the run's predictions.
        #[arg(long)]
        replace: bool,
        #[command(flatten)]
        fix: PredictFix,
    },
    /// The gap model on its own: estimate, or predict male e0 from stored female trajectories.
    #[command(subcommand)]
    Gap(GapCmd),
    /// e0.diagnose (Raftery-Lewis), with R-hat and effective sizes for every parameter.
    Diagnose {
        /// The run folder (made by fit or run).
        #[arg(long)]
        run: PathBuf,
        /// e0.diagnose's thin (default: [diagnose] thin, bayesLife's 225).
        #[arg(long)]
        thin: Option<u64>,
        /// e0.diagnose's burn-in (default: [diagnose] burnin, bayesLife's 10000).
        #[arg(long)]
        burnin: Option<u64>,
        #[command(flatten)]
        fix: DiagnoseFix,
    },
    /// MortCast 2.8-0's schedules for a work folder (rates.csv, e0.csv -> mx.csv).
    Mortcast(mortcast_cmd::MortcastArgs),
    /// What bayesLife's preparation would do with an e0 file: countries, years, gains, outliers.
    Check {
        /// A run's TOML file (its [data] settings are checked).
        #[arg(long, conflicts_with = "e0")]
        config: Option<PathBuf>,
        /// An e0 file.
        #[arg(long, required_unless_present = "config")]
        e0: Option<PathBuf>,
        /// The file's layout (default: detected from its header).
        #[arg(long, value_enum)]
        format: Option<FormatArg>,
        /// bayesLife's start.year.
        #[arg(long, default_value_t = 1873)]
        start: i32,
        /// bayesLife's present.year.
        #[arg(long, default_value_t = 2020)]
        present: i32,
        /// Include code 3 joins the estimation (bayesLife's include.hiv.countries).
        #[arg(long)]
        include_hiv_countries: bool,
        /// bayesLife's constant.variance.
        #[arg(long)]
        constant_variance: bool,
        /// Per-country bounds (bayesLife's country.overwrites), checked.
        #[arg(long)]
        country_overwrites: Option<PathBuf>,
        /// A male e0 file, checked to cover the run's countries.
        #[arg(long)]
        male: Option<PathBuf>,
    },
    /// Prepare an e0 file as bayesLife does and write the result (gains, levels, spread).
    #[command(hide = true)]
    Prepare {
        #[arg(long)]
        e0: PathBuf,
        #[arg(long)]
        start: i32,
        #[arg(long)]
        present: i32,
        #[arg(long)]
        out: PathBuf,
    },
    /// Compare lifex's preparation with bayesLife's (as dumped by bench/r_dump_prepared.R),
    /// bit for bit.
    #[command(hide = true)]
    CheckPrepared {
        #[arg(long)]
        e0: PathBuf,
        #[arg(long)]
        start: i32,
        #[arg(long)]
        present: i32,
        /// bayesLife's prepared data: country_code, year, e0, dct, loess.
        #[arg(long)]
        r_dldata: PathBuf,
    },
    /// Run MCMC chains of the annual female e0 model (no run folder; for benchmarks).
    #[command(hide = true)]
    Mcmc {
        #[arg(long)]
        e0: PathBuf,
        #[arg(long)]
        start: i32,
        #[arg(long)]
        present: i32,
        /// Iterations per chain, counting the starting state as iteration 1 (as bayesLife does).
        #[arg(long)]
        iter: u64,
        #[arg(long, default_value_t = 20)]
        thin: u64,
        #[arg(long, default_value_t = 3)]
        chains: usize,
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// Worker threads in all (chains run in parallel).
        #[arg(long, default_value_t = 1)]
        threads: usize,
        /// Update the countries of an iteration in parallel (the draws do not change).
        #[arg(long)]
        parallel_countries: bool,
        #[arg(long, value_enum, default_value_t = KernelArg::Fast)]
        kernel: KernelArg,
        /// Start each chain from the first stored draw of an R bayesLife simulation
        /// (its folder, holding mc1, mc2, ...).
        #[arg(long)]
        init_from_r: Option<PathBuf>,
        /// Write the chains here (world.csv, countries.csv, timing.csv, events.csv).
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// The replay mode: one chain with R's generators, as R's
    /// `run.e0.mcmc(nr.chains = 1, parallel = FALSE, seed = SEED)` runs it; with --r-chain, the
    /// comparison with that R chain, draw by draw.
    #[command(hide = true)]
    Replay {
        #[arg(long)]
        e0: PathBuf,
        #[arg(long)]
        start: i32,
        #[arg(long)]
        present: i32,
        /// R's seed (set.seed).
        #[arg(long)]
        seed: i32,
        #[arg(long)]
        iter: u64,
        #[arg(long, default_value_t = 1)]
        thin: u64,
        #[arg(long, value_enum, default_value_t = KernelArg::Exact)]
        kernel: KernelArg,
        /// lambda_k's starting value, as R's mcmc.options = list(lambda.k = list(ini = ...)).
        #[arg(long)]
        ini_lambda_k: Option<f64>,
        /// An R chain folder (mc1) of the same run, to compare with.
        #[arg(long)]
        r_chain: Option<PathBuf>,
        /// Relative difference above which two draws differ (R writes 15 digits).
        #[arg(long, default_value_t = 1e-13)]
        tol: f64,
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// MDMx's final forecast recomputed from R bayesLife's stored chains, with R's generators
    /// and seeds (seed + chain): female e0 from every stored draw after burn-in, male e0 through
    /// the gap model, pooled; writes MDMx's forecasts.csv, lowtail.csv, gap.csv and redraws.csv.
    #[command(hide = true)]
    ForecastFromR {
        /// The female e0 file bayesLife read (the run's female.tsv).
        #[arg(long)]
        e0: PathBuf,
        /// The male e0 file bayesLife read (male.tsv).
        #[arg(long)]
        male: PathBuf,
        /// The run's settings.json.
        #[arg(long)]
        settings: PathBuf,
        /// R's simulation folder (mc1, mc2, ...).
        #[arg(long)]
        r_sim: PathBuf,
        /// R's gap-model estimates (bench/r_gap_estimates.R); without it lifex estimates them.
        #[arg(long)]
        gap_estimates: Option<PathBuf>,
        /// Threads (the chains are forecast in parallel; the results do not change).
        #[arg(long, default_value_t = 3)]
        threads: usize,
        /// Only the world fit's populations (for R simulations without the added ones).
        #[arg(long)]
        main_only: bool,
        /// Another base seed for the trajectories (default: the run's, as R used it).
        #[arg(long)]
        seed: Option<i32>,
        #[arg(long)]
        out: PathBuf,
        /// MDMx's rates for MortCast (see run-job): MortCast's schedules for the median forecast.
        #[arg(long)]
        rates: Option<PathBuf>,
        /// codes.csv (pop, country_code); default: beside --e0.
        #[arg(long)]
        codes: Option<PathBuf>,
    },
    /// One of MDMx's bayesLife runs done by lifex alone (chains, MDMx's convergence loop, the
    /// added populations, the gap model and the forecast), writing MDMx's files.
    #[command(hide = true)]
    RunJob {
        /// The female e0 file (the job's female.csv, or the female.tsv bayesLife read).
        #[arg(long)]
        e0: PathBuf,
        #[arg(long)]
        male: PathBuf,
        /// The job's settings.json.
        #[arg(long)]
        settings: PathBuf,
        #[arg(long, default_value_t = 3)]
        threads: usize,
        #[arg(long)]
        out: PathBuf,
        /// MDMx's rates for MortCast (rates.csv: pop, sex, year, age, mx): with it, MortCast's
        /// schedules for the median forecast are written to <out>/mortcast/mx.csv.
        #[arg(long)]
        rates: Option<PathBuf>,
        /// codes.csv (pop, country_code); default: beside --e0.
        #[arg(long)]
        codes: Option<PathBuf>,
    },
    /// Geweke's joint-distribution test of the sweep on synthetic data.
    #[command(hide = true)]
    Geweke {
        #[arg(long, default_value_t = 400_000)]
        draws: usize,
        #[arg(long, default_value_t = 1)]
        seed: u64,
        #[arg(long, value_enum, default_value_t = SumLimits::Wide)]
        sum_limits: SumLimits,
        #[arg(long, value_enum, default_value_t = PriorArg::Joint)]
        prior: PriorArg,
        #[arg(long, value_enum, default_value_t = KernelArg::Fast)]
        kernel: KernelArg,
    },
}

type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(code) => code,
        Err(e) => {
            eprintln!("lifex: error: {e}");
            ExitCode::FAILURE
        }
    }
}

/// `run` and `fit`'s settings, with the command line's overrides.
fn settings(a: &RunArgs) -> Res<(config::Settings, PathBuf, bool)> {
    let (mut s, out, replace) = config::load(&a.config, a.profile.as_deref(), &a.fixes)?;
    if let Some(t) = a.threads {
        if t == 0 {
            return Err("--threads must be at least 1".into());
        }
        s.mcmc.threads = Some(t);
    }
    Ok((s, a.out.clone().unwrap_or(out), a.replace || replace))
}

fn run(cli: Cli) -> Res<ExitCode> {
    match cli.cmd {
        Cmd::Run(a) => {
            let (s, out, replace) = settings(&a)?;
            run::run(s, &out, replace, Some(&a.config))?;
        }
        Cmd::Fit(a) => {
            let (s, out, replace) = settings(&a)?;
            fit::fit(s, &out, replace, Some(&a.config))?;
        }
        Cmd::Continue { run, iter, threads } => fit::continue_run(&run, iter, threads)?,
        Cmd::Extra {
            run,
            e0,
            format,
            countries,
            burnin,
            thin,
            country_overwrites,
            seed,
            threads,
            fix,
        } => {
            if thin == 0 {
                return Err("--thin must be at least 1".into());
            }
            let cfg = config::ExtraConfig {
                e0,
                format: format.map(|f| f.format()),
                countries,
                burnin,
                thin,
                country_overwrites,
                seed,
            };
            extra_cmd::extra_with_fixes(&run, &cfg, threads, &fix.fixes)?;
        }
        Cmd::Predict {
            run,
            end_year,
            burnin,
            nr_traj,
            seed,
            no_male,
            trajectories,
            replace,
            fix,
        } => predict::predict(
            &run,
            &predict::PredictArgs {
                end_year,
                burnin,
                nr_traj,
                seed,
                no_male,
                trajectories,
                replace,
                fixes: fix.fixes,
            },
        )?,
        Cmd::Gap(GapCmd::Estimate { run, fix }) => predict::gap_estimate(&run, &fix.fixes)?,
        Cmd::Gap(GapCmd::Predict { run, seed, fix }) => {
            predict::gap_predict(&run, seed, &fix.fixes)?
        }
        Cmd::Diagnose {
            run,
            thin,
            burnin,
            fix,
        } => {
            let green = run::diagnose(&run, thin, burnin, &fix.fixes)?;
            eprintln!(
                "lifex: e0.diagnose: {}",
                if green { "converged" } else { "not converged" }
            );
        }
        Cmd::Mortcast(a) => mortcast_cmd::run(a)?,
        Cmd::Check {
            config: cfg,
            e0,
            format,
            start,
            present,
            include_hiv_countries,
            constant_variance,
            country_overwrites,
            male,
        } => {
            let args = match cfg {
                Some(p) => {
                    let (s, _, _) = config::load(&p, None, &[])?;
                    let opts = s.options(Vec::new())?;
                    check::CheckArgs {
                        e0: s.data.female.clone(),
                        format: s.data.format,
                        start_year: s.data.start_year,
                        present_year: s.data.present_year,
                        include_hiv_countries: s.data.include_hiv_countries,
                        constant_variance: s.data.constant_variance,
                        country_overwrites: s.data.country_overwrites.clone(),
                        male: s.data.male.clone(),
                        outliers: opts.outliers,
                    }
                }
                None => check::CheckArgs {
                    e0: e0.ok_or("give --e0 or --config")?,
                    format: format.map(|f| f.format()),
                    start_year: start,
                    present_year: present,
                    include_hiv_countries,
                    constant_variance,
                    country_overwrites,
                    male,
                    outliers: Options::annual().outliers,
                },
            };
            if !check::check(&args)? {
                return Ok(ExitCode::FAILURE);
            }
        }
        Cmd::Prepare {
            e0,
            start,
            present,
            out,
        } => {
            let p = dev::load(&e0, start, present)?;
            dev::write_prepared(&p, &out)?;
            eprintln!(
                "{} countries ({} in the estimation), {} years, {} gains",
                p.n_countries(),
                p.n_estimation,
                p.years.len(),
                p.n_observations()
            );
        }
        Cmd::CheckPrepared {
            e0,
            start,
            present,
            r_dldata,
        } => dev::check_prepared(&dev::load(&e0, start, present)?, &r_dldata)?,
        Cmd::Mcmc {
            e0,
            start,
            present,
            iter,
            thin,
            chains,
            seed,
            threads,
            parallel_countries,
            kernel: k,
            init_from_r,
            out,
        } => mcmc(
            &e0,
            (start, present),
            (iter, thin, chains, seed),
            threads,
            parallel_countries,
            k,
            init_from_r,
            out,
        )?,
        Cmd::Replay {
            e0,
            start,
            present,
            seed,
            iter,
            thin,
            kernel: k,
            ini_lambda_k,
            r_chain,
            tol,
            out,
        } => {
            let p = dev::load(&e0, start, present)?;
            let model = Model::new(&p, &Options::annual());
            let o = lifex_core::mcmc::run_chain_replay(
                &model,
                seed,
                iter,
                thin,
                kernel(k),
                ini_lambda_k,
            )?;
            eprintln!(
                "replay: {} countries, {iter} iterations in {:.2} s ({:.4} ms per iteration), {} kernel; {:?}",
                p.n_countries(),
                o.seconds,
                o.seconds / (iter - 1) as f64 * 1e3,
                kernel_name(k),
                o.events
            );
            if let Some(out) = &out {
                lifex_io::write_draws(out, &[&o.draws], &p.codes)?;
            }
            if let Some(dir) = r_chain {
                dev::compare_replay(&o.draws, &dir, &p.codes, tol)?;
            }
        }
        Cmd::ForecastFromR {
            e0,
            male,
            settings,
            r_sim,
            gap_estimates,
            threads,
            main_only,
            seed,
            out,
            rates,
            codes,
        } => {
            dev::forecast_from_r(
                &e0,
                &male,
                &settings,
                &r_sim,
                gap_estimates.as_deref(),
                threads,
                main_only,
                seed,
                &out,
            )?;
            if let Some(r) = rates {
                let codes = codes.unwrap_or_else(|| e0.with_file_name("codes.csv"));
                let s: dev::JobSettings =
                    serde_json::from_str(&std::fs::read_to_string(&settings)?)?;
                let rows = dev::read_forecast_rows(&out.join("forecasts.csv"))?;
                mortcast_cmd::schedules_after_forecast(&rows, s.origin, &codes, &r, &out)?;
            }
        }
        Cmd::RunJob {
            e0,
            male,
            settings,
            threads,
            out,
            rates,
            codes,
        } => {
            job::run_job(&e0, &male, &settings, threads, &out)?;
            if let Some(r) = rates {
                let codes = codes.unwrap_or_else(|| e0.with_file_name("codes.csv"));
                let s: dev::JobSettings =
                    serde_json::from_str(&std::fs::read_to_string(&settings)?)?;
                let rows = dev::read_forecast_rows(&out.join("forecasts.csv"))?;
                mortcast_cmd::schedules_after_forecast(&rows, s.origin, &codes, &r, &out)?;
            }
        }
        Cmd::Geweke {
            draws,
            seed,
            sum_limits,
            prior,
            kernel: k,
        } => {
            let mut cfg = GewekeConfig::exactness(draws, seed);
            if let SumLimits::Bayeslife = sum_limits {
                cfg.opts.sum_triangle_lim = Options::annual().sum_triangle_lim;
            }
            cfg.prior_mode = match prior {
                PriorArg::Joint => PriorMode::Joint,
                PriorArg::PerCountry => PriorMode::PerCountry,
            };
            cfg.kernel = kernel(k);
            let r = lifex_core::geweke::run(&cfg)?;
            println!("statistic,mean_prior,se_prior,mean_sampler,se_sampler,z");
            for s in &r.stats {
                println!(
                    "{},{:e},{:e},{:e},{:e},{:.3}",
                    s.name, s.mean_mc, s.se_mc, s.mean_sc, s.se_sc, s.z
                );
            }
            eprintln!(
                "largest |z| {:.2} over {} statistics; {:.1} s; {:?}",
                r.max_abs_z(),
                r.stats.len(),
                r.seconds,
                r.events
            );
        }
    }
    Ok(ExitCode::SUCCESS)
}

/// `lifex mcmc`: chains without a run folder, for benchmarks.
#[allow(clippy::too_many_arguments)]
fn mcmc(
    e0: &std::path::Path,
    (start, present): (i32, i32),
    (iter, thin, chains, seed): (u64, u64, usize, u64),
    threads: usize,
    parallel_countries: bool,
    k: KernelArg,
    init_from_r: Option<PathBuf>,
    out: Option<PathBuf>,
) -> Res<()> {
    if iter < 2 {
        return Err("--iter must be at least 2".into());
    }
    let p = dev::load(e0, start, present)?;
    let model = Model::new(&p, &Options::annual());
    let inits: Vec<State> = match &init_from_r {
        Some(dir) => (0..chains)
            .map(|c| lifex_io::read_r_chain_start(&dir.join(format!("mc{}", c + 1)), &p.codes))
            .collect::<Result<_, _>>()?,
        None => (0..chains)
            .map(|c| initial_state(&model, seed, c, chains))
            .collect(),
    };
    let cfg = SweepConfig {
        kernel: kernel(k),
        parallel: parallel_countries,
    };
    eprintln!(
        "{} countries, {} gains; {chains} chains of {iter} iterations, thin {thin}, \
         {threads} threads{}, {} kernel",
        p.n_countries(),
        p.n_observations(),
        if parallel_countries {
            ", countries in parallel"
        } else {
            ""
        },
        kernel_name(k)
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()?;
    let t0 = std::time::Instant::now();
    let outputs: Vec<ChainOutput> = pool.install(|| {
        inits
            .into_par_iter()
            .enumerate()
            .map(|(c, init)| run_chain(&model, init, iter, thin, seed, c, cfg))
            .collect::<Result<Vec<_>, _>>()
    })?;
    let wall = t0.elapsed().as_secs_f64();
    let nc = p.n_countries() as f64;
    for (i, o) in outputs.iter().enumerate() {
        let per_iter = o.seconds / (iter - 1) as f64;
        eprintln!(
            "chain {}: {:.2} s, {:.4} ms per iteration, {:.2} us per country-iteration; {:?}",
            i + 1,
            o.seconds,
            per_iter * 1e3,
            per_iter / nc * 1e6,
            o.events
        );
    }
    eprintln!("wall time {wall:.2} s");
    if let Some(out) = out {
        let refs: Vec<&_> = outputs.iter().map(|o| &o.draws).collect();
        lifex_io::write_draws(&out, &refs, &p.codes)?;
        let mut f = File::create(out.join("timing.csv"))?;
        writeln!(
            f,
            "chain,iterations,countries,seconds,ms_per_iteration,us_per_country_iteration,threads,parallel_countries,kernel,wall_seconds"
        )?;
        for (i, o) in outputs.iter().enumerate() {
            let per_iter = o.seconds / (iter - 1) as f64;
            writeln!(
                f,
                "{},{},{},{},{},{},{},{},{},{}",
                i + 1,
                iter,
                p.n_countries(),
                o.seconds,
                per_iter * 1e3,
                per_iter / nc * 1e6,
                threads,
                parallel_countries,
                kernel_name(k),
                wall
            )?;
        }
        let mut f = File::create(out.join("events.csv"))?;
        writeln!(
            f,
            "chain,rnorm_trunc_maxit,rgamma_ltrunc_maxit,world_delta_retries,country_delta_retries,delta_sweeps_exhausted"
        )?;
        for (i, o) in outputs.iter().enumerate() {
            let e = &o.events;
            writeln!(
                f,
                "{},{},{},{},{},{}",
                i + 1,
                e.rnorm_trunc_maxit,
                e.rgamma_ltrunc_maxit,
                e.world_delta_retries,
                e.country_delta_retries,
                e.delta_sweeps_exhausted
            )?;
        }
        eprintln!("chains written to {}", out.display());
    }
    Ok(())
}
