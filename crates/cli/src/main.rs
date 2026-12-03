//! The lifex command-line program.
//!
//! ```text
//! lifex prepare --e0 FILE --start YEAR --present YEAR --out DIR
//! lifex mcmc    --e0 FILE --start YEAR --present YEAR --iter N --thin T --chains C --seed S
//!               [--threads K] [--parallel-countries] [--kernel fast|exact]
//!               [--init-from-r SIMDIR] [--out DIR]
//! lifex geweke  --draws N --seed S [--sum-limits bayeslife|wide] [--prior joint|per-country]
//! ```

use clap::{Parser, Subcommand, ValueEnum};
use lifex_core::data::{Prepared, prepare};
use lifex_core::geweke::{GewekeConfig, PriorMode};
use lifex_core::mcmc::{ChainOutput, Kernel, Model, State, SweepConfig, initial_state, run_chain};
use lifex_core::options::Options;
use rayon::prelude::*;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

#[derive(Parser)]
#[command(
    name = "lifex",
    version,
    about = "An independent port of bayesLife 5.3-1's annual e0 model (in development; not bayesLife)"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Clone, Copy, ValueEnum)]
enum KernelArg {
    Fast,
    Exact,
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
enum Cmd {
    /// Prepare an e0 file as bayesLife does and write the result (gains, levels, spread).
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
    /// Run MCMC chains of the annual female e0 model.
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
    /// Geweke's joint-distribution test of the sweep on synthetic data.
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
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("lifex: error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn load(e0: &Path, start: i32, present: i32) -> Res<Prepared> {
    let table = lifex_io::read_e0_table(e0)?;
    Ok(prepare(&table, start, present, &Options::annual())?)
}

fn kernel(k: KernelArg) -> Kernel {
    match k {
        KernelArg::Fast => Kernel::Fast,
        KernelArg::Exact => Kernel::Exact,
    }
}

fn kernel_name(k: KernelArg) -> &'static str {
    match k {
        KernelArg::Fast => "fast",
        KernelArg::Exact => "exact",
    }
}

fn write_prepared(p: &Prepared, out: &Path) -> Res<()> {
    std::fs::create_dir_all(out)?;
    let mut f = File::create(out.join("dldata.csv"))?;
    writeln!(f, "country_code,year,e0,dct,loess")?;
    for (j, code) in p.codes.iter().enumerate() {
        let d = &p.data[j];
        for t in 0..d.len() {
            writeln!(
                f,
                "{code},{},{:e},{:e},{:e}",
                d.years[t], d.e0[t], d.dct[t], d.loess[t]
            )?;
        }
    }
    let mut f = File::create(out.join("summary.csv"))?;
    writeln!(f, "key,value")?;
    writeln!(f, "nr_countries,{}", p.n_countries())?;
    writeln!(f, "nr_countries_estimation,{}", p.n_estimation)?;
    writeln!(f, "years,{}", p.years.len())?;
    writeln!(f, "observations,{}", p.n_observations())?;
    writeln!(f, "psi_shape,{:e}", p.psi_shape)?;
    Ok(())
}

/// Compares the prepared data with bayesLife's, country by country, bit for bit.
fn check_prepared(p: &Prepared, r_dldata: &Path) -> Res<()> {
    use std::collections::BTreeMap;
    let mut rdr = csv::Reader::from_path(r_dldata)?;
    // country -> (years, e0, dct, loess)
    type Rows = (Vec<i32>, Vec<f64>, Vec<f64>, Vec<f64>);
    let mut r: BTreeMap<i64, Rows> = BTreeMap::new();
    for rec in rdr.records() {
        let rec = rec?;
        let f = |i: usize| lifex_io::parse_r_number(&rec[i]);
        let code = f(0)? as i64;
        let e = r.entry(code).or_default();
        e.0.push(f(1)? as i32);
        e.1.push(f(2)?);
        e.2.push(f(3)?);
        e.3.push(f(4)?);
    }
    let (mut gains, mut identical, mut countries) = (0usize, 0usize, 0usize);
    let mut problems = Vec::new();
    for (j, code) in p.codes.iter().enumerate() {
        let d = &p.data[j];
        let Some(rr) = r.get(code) else {
            problems.push(format!("country {code}: not in bayesLife's data"));
            continue;
        };
        countries += 1;
        if rr.0 != d.years {
            problems.push(format!("country {code}: other years of gains"));
            continue;
        }
        for t in 0..d.len() {
            gains += 1;
            let same = rr.1[t].to_bits() == d.e0[t].to_bits()
                && rr.2[t].to_bits() == d.dct[t].to_bits()
                && rr.3[t].to_bits() == d.loess[t].to_bits();
            if same {
                identical += 1;
            } else if problems.len() < 20 {
                problems.push(format!(
                    "country {code}, year {}: values differ",
                    d.years[t]
                ));
            }
        }
    }
    let only_r: Vec<i64> = r.keys().filter(|c| !p.codes.contains(c)).copied().collect();
    println!(
        "{countries} countries and {gains} gains compared: {identical} bit-identical; \
         bayesLife's countries not in lifex's run: {only_r:?}"
    );
    for pr in &problems {
        println!("  {pr}");
    }
    if problems.is_empty() && identical == gains {
        Ok(())
    } else {
        Err("the prepared data differ".into())
    }
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else if b == 0.0 {
        (a - b).abs()
    } else {
        ((a - b) / b).abs()
    }
}

/// Compares a replayed chain with R's, stored draw by stored draw: the draws agree while every
/// parameter is within `tol` (relative) of R's 15-digit value.
fn compare_replay(d: &lifex_core::mcmc::Draws, dir: &Path, codes: &[i64], tol: f64) -> Res<()> {
    let (rw, rc) = lifex_io::read_r_chain(dir, codes)?;
    let n = d.len().min(rw.len());
    let c = codes.len();
    let mut max_agree = 0.0f64;
    let mut first_diff: Option<(usize, String, f64, f64)> = None;
    for k in 0..n {
        let mut worst = (0.0f64, String::new(), 0.0, 0.0);
        for (j, name) in lifex_core::mcmc::WORLD_NAMES.iter().enumerate() {
            let r = rel(d.world[k][j], rw[k][j]);
            if r > worst.0 {
                worst = (r, name.to_string(), d.world[k][j], rw[k][j]);
            }
        }
        for (cj, code) in codes.iter().enumerate() {
            let ours = &d.countries[k * c + cj];
            let theirs = &rc[cj][k];
            for (j, name) in lifex_core::mcmc::COUNTRY_NAMES.iter().enumerate() {
                let r = rel(ours[j], theirs[j]);
                if r > worst.0 {
                    worst = (r, format!("{name} of {code}"), ours[j], theirs[j]);
                }
            }
        }
        if worst.0 > tol {
            first_diff = Some((k, worst.1, worst.2, worst.3));
            break;
        }
        max_agree = max_agree.max(worst.0);
    }
    match first_diff {
        None => println!(
            "replay agrees with R on all {n} stored draws (iterations 1 to {}): every parameter \
             within {max_agree:.2e} of R's 15-digit values",
            d.iters[n - 1]
        ),
        Some((k, name, a, b)) => println!(
            "replay agrees with R on stored draws 1 to {k} (iterations 1 to {}), within \
             {max_agree:.2e}; at iteration {} {name} is {a:e} in lifex, {b:e} in R",
            d.iters[k.saturating_sub(1)],
            d.iters[k]
        ),
    }
    Ok(())
}

fn run(cli: Cli) -> Res<()> {
    match cli.cmd {
        Cmd::Prepare {
            e0,
            start,
            present,
            out,
        } => {
            let p = load(&e0, start, present)?;
            write_prepared(&p, &out)?;
            eprintln!(
                "{} countries ({} in the estimation), {} years, {} gains",
                p.n_countries(),
                p.n_estimation,
                p.years.len(),
                p.n_observations()
            );
            Ok(())
        }
        Cmd::CheckPrepared {
            e0,
            start,
            present,
            r_dldata,
        } => check_prepared(&load(&e0, start, present)?, &r_dldata),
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
        } => {
            if iter < 2 {
                return Err("--iter must be at least 2".into());
            }
            let p = load(&e0, start, present)?;
            let model = Model::new(&p, &Options::annual());
            let inits: Vec<State> = match &init_from_r {
                Some(dir) => (0..chains)
                    .map(|c| {
                        lifex_io::read_r_chain_start(&dir.join(format!("mc{}", c + 1)), &p.codes)
                    })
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
            let p = load(&e0, start, present)?;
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
                compare_replay(&o.draws, &dir, &p.codes, tol)?;
            }
            Ok(())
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
            Ok(())
        }
    }
}
