//! The lifex program end to end, on the synthetic e0 file and on wpp2019 (the example's files):
//! a continued chain equals one run without a stop, the threads do not change the draws, the
//! extra step, the predictions and the gap model write their files, the fixes are recorded, and
//! MDMx's `run-job` still runs.

use lifex_cli::config;
use lifex_cli::fit::{ContinueIter, continue_run, fit};
use lifex_cli::runfolder::RunDir;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// A fresh folder for one test.
fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("lifex-test-{name}-{}", std::process::id()));
    if d.exists() {
        std::fs::remove_dir_all(&d).unwrap();
    }
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Writes a TOML file in `dir` and loads it.  The tests write paths as TOML literal strings
/// (single quotes), in which a Windows path's backslashes are not escapes.
fn settings(dir: &Path, toml: &str, fixes: &[&str]) -> config::Settings {
    let p = dir.join("run.toml");
    std::fs::write(&p, toml).unwrap();
    let f: Vec<String> = fixes.iter().map(|s| s.to_string()).collect();
    config::load(&p, None, &f).unwrap().0
}

fn synth_toml(iter: u64, threads: usize) -> String {
    format!(
        "[data]\nfemale = '{}'\nstart_year = 1905\npresent_year = 1958\n\
         [mcmc]\nnr_chains = 2\niter = {iter}\nthin = 4\nseed = 7\nthreads = {threads}\n\
         [predict]\nend_year = 1980\nburnin = 20\n",
        root().join("fixtures/synth_e0.csv").display()
    )
}

fn read(p: &Path) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

#[test]
fn a_continued_chain_equals_one_run() {
    let d = scratch("continue");
    let one = fit(
        settings(&d, &synth_toml(100, 2), &[]),
        &d.join("one"),
        false,
        None,
    )
    .unwrap();
    let two = fit(
        settings(&d, &synth_toml(40, 2), &[]),
        &d.join("two"),
        false,
        None,
    )
    .unwrap();
    continue_run(&two, ContinueIter::N(60), None).unwrap();
    for k in 1..=2 {
        for f in ["world.csv", "countries.csv"] {
            let a = read(&one.join(format!("chains/{k}/{f}")));
            let b = read(&two.join(format!("chains/{k}/{f}")));
            assert_eq!(a, b, "chain {k}, {f}");
        }
    }
    let (_, m) = RunDir::open(&two).unwrap();
    assert_eq!(m.chains[0].iter, 100);
    assert_eq!(m.steps.len(), 2);
    // the threads do not change the draws
    let three = fit(
        settings(&d, &synth_toml(100, 5), &[]),
        &d.join("three"),
        false,
        None,
    )
    .unwrap();
    for f in ["world.csv", "countries.csv"] {
        assert_eq!(
            read(&one.join(format!("chains/2/{f}"))),
            read(&three.join(format!("chains/2/{f}")))
        );
    }
    // a run folder is not replaced without --replace, and only a lifex run folder is
    let again = fit(
        settings(&d, &synth_toml(10, 1), &[]),
        &d.join("one"),
        false,
        None,
    );
    assert!(again.unwrap_err().to_string().contains("not empty"));
    std::fs::create_dir_all(d.join("other")).unwrap();
    std::fs::write(d.join("other/keep.txt"), "x").unwrap();
    let other = fit(
        settings(&d, &synth_toml(10, 1), &[]),
        &d.join("other"),
        true,
        None,
    );
    assert!(
        other
            .unwrap_err()
            .to_string()
            .contains("not a lifex run folder")
    );
    assert!(d.join("other/keep.txt").exists());
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn the_extra_step_adds_and_reprocesses_populations() {
    let d = scratch("extra");
    let run = fit(
        settings(&d, &synth_toml(60, 2), &[]),
        &d.join("run"),
        false,
        None,
    )
    .unwrap();
    let cfg = config::ExtraConfig {
        e0: None,
        format: None,
        countries: vec![90005],
        burnin: 8,
        thin: 1,
        country_overwrites: None,
        seed: None,
    };
    lifex_cli::extra_cmd::extra(&run, &cfg, None).unwrap();
    let pops = read(&run.join("populations.csv"));
    // the prediction-only populations are processed again; the left-out one is appended
    assert!(pops.contains(",90003,Synthetic 3,extra,1,"), "{pops}");
    assert!(pops.contains(",90007,Synthetic 7,extra,1,"), "{pops}");
    assert!(pops.contains(",90005,Synthetic 5,extra,0,"), "{pops}");
    assert!(pops.contains(",90001,Synthetic 1,estimation,2,"), "{pops}");
    let (rd, m) = RunDir::open(&run).unwrap();
    assert_eq!(m.extra_steps.len(), 1);
    assert_eq!(m.extra_steps[0].added, [90005]);
    let data = lifex_cli::rundata::load(&rd, &m).unwrap();
    let chains = lifex_cli::fit::load_chains(&rd, &m, &data.full.codes).unwrap();
    // four in the estimation, two predicted only (processed again), one added
    assert_eq!(chains[0].n_countries, 7);
    // the world fit's draws are unchanged by the extra step
    let main = lifex_cli::fit::load_chains(&rd, &m, &data.main.codes).unwrap();
    let nf = data.full.n_countries();
    let nm = data.main.n_countries();
    for k in 0..main[0].len() {
        assert_eq!(chains[0].world[k], main[0].world[k]);
        assert_eq!(
            chains[0].countries[k * nf],
            main[0].countries[k * nm],
            "the first estimation population"
        );
    }
    // the fix extra_from_all_chains can be given to the step itself, which records it; a fix
    // that does nothing there is refused
    let again = config::ExtraConfig {
        countries: Vec::new(),
        ..cfg.clone()
    };
    lifex_cli::extra_cmd::extra_with_fixes(&run, &again, None, &["extra_from_all_chains".into()])
        .unwrap();
    let (_, m) = RunDir::open(&run).unwrap();
    let step = m.steps.last().unwrap();
    assert_eq!(step.command, "extra");
    assert_eq!(
        step.details["fixes"],
        serde_json::json!(["extra_from_all_chains (bayesLife #12)"])
    );
    assert!(
        lifex_cli::extra_cmd::extra_with_fixes(&run, &again, None, &["lower_bound".into()])
            .unwrap_err()
            .to_string()
            .contains("does nothing in `lifex extra`")
    );
    // continuing after an extra step is refused, as lifex does not port it
    assert!(continue_run(&run, ContinueIter::N(10), None).is_err());
    // predictions of every population, without male data
    lifex_cli::predict::predict(&run, &Default::default()).unwrap();
    let q = read(&run.join("predictions/female/quantiles.csv"));
    let lines = q.lines().count() - 1;
    // 7 populations, 1958-1980, 17 quantiles
    assert_eq!(lines, 7 * 23 * 17);
    assert!(!run.join("predictions/male").exists());
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_diagnosis_that_cannot_be_computed_says_why_and_fails() {
    // 2 chains of 100 iterations, thin 4: 26 stored draws, far fewer than Raftery-Lewis's 600
    let d = scratch("diagnose");
    let run = fit(
        settings(&d, &synth_toml(100, 1), &[]),
        &d.join("run"),
        false,
        None,
    )
    .unwrap();
    let e = lifex_cli::run::diagnose(&run, Some(4), Some(0), &[])
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("Problem in e0.raftery.diag.")
            && e.contains("Each chain has 26, 26 draws")
            && e.contains("needs at least 600")
            && e.contains("lifex continue"),
        "{e}"
    );
    // the verdict and the step are written all the same
    let v: serde_json::Value = serde_json::from_str(&read(&run.join("convergence.json"))).unwrap();
    assert_eq!(v["status"], "error");
    let (_, m) = RunDir::open(&run).unwrap();
    assert_eq!(m.steps.last().unwrap().command, "diagnose");
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn the_manifest_records_the_values_in_force() {
    // an infinite bound, which JSON cannot hold as a number, and the defaults left unset
    let d = scratch("manifest");
    // per-country bounds for one population of the run and one that is not in it
    std::fs::write(
        d.join("bounds.txt"),
        "country_code\tk.c.prior.up\tz.c.prior.low\n90001\t1.5\tNA\n99999\t1\t0\n",
    )
    .unwrap();
    let toml = synth_toml(20, 1).replacen(
        "[mcmc]",
        &format!(
            "country_overwrites = '{}'\n[mcmc]",
            d.join("bounds.txt").display()
        ),
        1,
    ) + "[mcmc_options]\n\"Triangle.prior.up\" = [inf, inf, inf, inf]\n";
    let run = fit(settings(&d, &toml, &[]), &d.join("run"), false, None).unwrap();
    let (_, m) = RunDir::open(&run).unwrap();
    let s = &m.settings;
    let o = lifex_core::options::Options::annual();
    assert_eq!(
        s.mcmc_options.len(),
        lifex_core::options::Options::NAMES.len()
    );
    for (name, v) in &s.mcmc_options {
        if name == "Triangle.prior.up" {
            assert_eq!(v, &vec![f64::INFINITY; 4]);
        } else {
            assert_eq!(Some(v.clone()), o.get(name), "{name}");
        }
    }
    assert!(read(&run.join("manifest.json")).contains("\"Inf\""));
    assert_eq!(s.predict.seed, Some(7));
    assert_eq!(s.data.format, Some(lifex_cli::input::Format::Wide));
    assert_eq!(s.mcmc.mdmx.check_year, Some(1980));
    assert_eq!(s.mcmc.mdmx.burnin, Some(20));
    assert_eq!(s.predict.nr_traj, None);
    // fit says which per-country bounds are in force
    assert!(
        m.steps[0].notes.iter().any(|n| n
            == "per-country bounds (country_overwrites, bounds.txt): 1 population of the run \
                ([90001]), bounds k.c.prior.up; 1 row of populations not in the run ignored, as \
                in bayesLife"),
        "{:?}",
        m.steps[0].notes
    );
    // the run goes on from its manifest
    continue_run(&run, ContinueIter::N(10), None).unwrap();
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn a_continued_wpp2019_run_equals_one_run_bit_for_bit() {
    // wpp2019's 180 populations: a state read back one unit in the last place away from the one
    // saved (as serde_json's default parser reads about one double in ten) changes later draws
    // here within 60 iterations, which the synthetic file of a_continued_chain_equals_one_run
    // may not show
    let d = scratch("continue-wpp");
    let toml = |iter: u64| {
        format!(
            "[data]\nfemale = '{}'\nstart_year = 1950\npresent_year = 2020\n\
             [mcmc]\nnr_chains = 2\niter = {iter}\nthin = 10\nseed = 4711\nthreads = 2\n",
            root().join("examples/wpp2019/e0F.txt").display()
        )
    };
    let one = fit(settings(&d, &toml(120), &[]), &d.join("one"), false, None).unwrap();
    let two = fit(settings(&d, &toml(60), &[]), &d.join("two"), false, None).unwrap();
    continue_run(&two, ContinueIter::N(60), None).unwrap();
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    for k in 1..=2 {
        for f in ["world.csv", "countries.csv"] {
            let a = read(&one.join(format!("chains/{k}/{f}")));
            let b = read(&two.join(format!("chains/{k}/{f}")));
            assert!(a == b, "chain {k}, {f}: the continued run differs");
        }
        // the final states too, bit for bit
        let a = lifex_cli::runfolder::read_state(&one.join(format!("chains/{k}"))).unwrap();
        let b = lifex_cli::runfolder::read_state(&two.join(format!("chains/{k}"))).unwrap();
        assert_eq!(a.iter, 120);
        assert_eq!(b.iter, 120);
        assert_eq!(bits(&a.world), bits(&b.world));
        assert!(
            a.countries
                .iter()
                .zip(&b.countries)
                .all(|(x, y)| bits(x) == bits(y))
        );
        assert_eq!(a.rng_world, b.rng_world);
        assert_eq!(a.rng_countries, b.rng_countries);
    }
    std::fs::remove_dir_all(&d).unwrap();
}

fn wpp_toml(extra: &str) -> String {
    let ex = root().join("examples/wpp2019");
    format!(
        "[data]\nfemale = '{}'\nmale = '{}'\nstart_year = 1950\npresent_year = 2020\n\
         [mcmc]\nnr_chains = 2\niter = 30\nthin = 1\nseed = 11\n\
         [predict]\nend_year = 2040\nburnin = 10\nnr_traj = 30\n{extra}",
        ex.join("e0F.txt").display(),
        ex.join("e0M.txt").display()
    )
}

#[test]
fn a_wpp2019_run_predicts_both_sexes() {
    let d = scratch("wpp");
    let s = settings(
        &d,
        &wpp_toml("[diagnose]\nrun = false\n"),
        &["lower_bound=20"],
    );
    lifex_cli::run::run(s, &d.join("run"), false, None).unwrap();
    let run = d.join("run");
    for f in [
        "manifest.json",
        "populations.csv",
        "prepared.csv",
        "gap.csv",
        "predictions/female/quantiles.csv",
        "predictions/female/mean_sd.csv",
        "predictions/male/quantiles.csv",
        "predictions/male/mean_sd.csv",
        "inputs/female.txt",
        "inputs/male.txt",
    ] {
        assert!(run.join(f).exists(), "{f}");
    }
    let (rd, m) = RunDir::open(&run).unwrap();
    assert_eq!(m.settings.fixes.lower_bound.unwrap().value, 20.0);
    let predict = m.steps.iter().find(|s| s.command == "predict").unwrap();
    assert!(
        predict.details["fixes"].to_string().contains("lower_bound"),
        "the fixes in force are recorded"
    );
    // the inputs are checked against their SHA-256
    std::fs::write(run.join("inputs/male.txt"), "changed").unwrap();
    assert!(rd.input(&m, "male").is_err());
    std::fs::copy(
        root().join("examples/wpp2019/e0M.txt"),
        run.join("inputs/male.txt"),
    )
    .unwrap();
    // the female trajectories kept, then the male prediction from them on its own
    lifex_cli::predict::predict(
        &run,
        &lifex_cli::predict::PredictArgs {
            trajectories: true,
            replace: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(run.join("predictions/female/trajectories.csv.gz").exists());
    lifex_cli::predict::gap_predict(&run, Some(5), &[]).unwrap();
    assert!(run.join("predictions/male/trajectories.csv.gz").exists());
    let q = read(&run.join("predictions/male/quantiles.csv"));
    // 180 countries, 2020-2040, 17 quantiles; wpp2019's data end in 2018, so the male projection
    // starts from the female medians that fill 2019 and 2020
    assert_eq!(q.lines().count() - 1, 180 * 21 * 17);
    assert!(!q.contains("NA"), "every male quantile is a number");
    // the male medians of gap predict are those of predict, but for the random numbers
    let med = |p: &Path| -> f64 {
        read(p)
            .lines()
            .filter(|l| l.starts_with("392,2040,0.5,"))
            .map(|l| l.rsplit(',').next().unwrap().parse::<f64>().unwrap())
            .next()
            .unwrap()
    };
    assert!(med(&run.join("predictions/male/quantiles.csv")) > 70.0);
    // a prediction is not replaced without --replace
    assert!(lifex_cli::predict::predict(&run, &Default::default()).is_err());
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn run_job_still_runs_mdmx_jobs() {
    let d = scratch("runjob");
    let ex = root().join("examples/wpp2019");
    let settings = r#"{"nr_chains": 2, "iter": 30, "thin": 2, "burnin": 10, "iter_incr": 10,
        "max_loops": 2, "rhat_max": 1.05, "tol_median": 0.1, "tol_bounds": 0.2, "seed": 3,
        "origin": 2020, "end_year": 2030, "start_year": 1950, "extra": [], "e0_lower": 0.0,
        "e0_max_tries": 50, "jmale": true, "diag_thin": 2}"#;
    std::fs::write(d.join("settings.json"), settings).unwrap();
    lifex_cli::job::run_job(
        &ex.join("e0F.txt"),
        &ex.join("e0M.txt"),
        &d.join("settings.json"),
        2,
        &d.join("out"),
    )
    .unwrap();
    for f in [
        "forecasts.csv",
        "diagnostics.csv",
        "gap.csv",
        "redraws.csv",
        "lowtail.csv",
        "timing.csv",
    ] {
        assert!(d.join("out").join(f).exists(), "{f}");
    }
    let fc = read(&d.join("out/forecasts.csv"));
    assert!(fc.starts_with("country_code,sex,year,median,q10,q90,q025,q975\n"));
    // 180 countries, 3 sexes, 2021-2030
    assert_eq!(fc.lines().count() - 1, 180 * 3 * 10);
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn bad_settings_are_refused_with_a_clear_message() {
    let d = scratch("bad");
    let p = d.join("run.toml");
    let f = root().join("fixtures/synth_e0.csv");
    let load = |text: &str| {
        std::fs::write(&p, text).unwrap();
        config::load(&p, None, &[])
            .map(|_| ())
            .unwrap_err()
            .to_string()
    };
    let base = format!("[data]\nfemale = '{}'\n", f.display());
    assert!(load(&format!("{base}start = 1950\n")).contains("unknown field"));
    assert!(
        load(&format!(
            "{base}[mcmc_options]\nTriangle.c.prior.lwo = [0,0,0,0]\n"
        ))
        .contains(
            "unknown setting 'Triangle.c.prior.lwo' (the 59 names lifex reads are listed in \
                   docs/formats.md, section 1.4)"
        )
    );
    assert!(load(&format!("{base}[mcmc_options]\nauto.conf.iter = 5\n")).contains("[mcmc.auto]"));
    assert!(load(&format!("{base}[fixes]\nlower_bnd = 0\n")).contains("unknown fix"));
    assert!(load(&format!("{base}[mcmc]\nthin = 0\n")).contains("thin"));
    // a run's mcmc_options reach the options, by either form of the name
    std::fs::write(
        &p,
        format!(
            "{base}[mcmc_options]\nnu = 5\n[mcmc_options.Triangle.c]\nprior.up = [90, 95, 45, 95]\n"
        ),
    )
    .unwrap();
    let (s, _, _) = config::load(&p, Some("mdmx"), &[]).unwrap();
    let o = s.options(Vec::new()).unwrap();
    assert_eq!(o.nu, 5.0);
    assert_eq!(o.triangle_c.prior_up, [90.0, 95.0, 45.0, 95.0]);
    assert_eq!(s.fixes, lifex_cli::fixes::Fixes::mdmx());
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn the_program_answers() {
    let exe = env!("CARGO_BIN_EXE_lifex");
    let out = std::process::Command::new(exe)
        .arg("--version")
        .output()
        .unwrap();
    let v = String::from_utf8_lossy(&out.stdout);
    assert!(
        v.contains("bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0"),
        "{v}"
    );
    let out = std::process::Command::new(exe)
        .arg("--help")
        .output()
        .unwrap();
    let h = String::from_utf8_lossy(&out.stdout);
    for c in [
        "run", "fit", "continue", "extra", "predict", "gap", "diagnose", "mortcast", "check",
    ] {
        assert!(h.contains(&format!("\n  {c} ")), "--help lists {c}");
    }
    assert!(h.contains("MDMx and development commands") && h.contains("run-job"));
    // check: wpp2019 passes; a file with a bad include code fails
    let ok = std::process::Command::new(exe)
        .args(["check", "--e0"])
        .arg(root().join("examples/wpp2019/e0F.txt"))
        .args(["--start", "1950"])
        .output()
        .unwrap();
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stdout)
    );
    let d = scratch("check");
    let bad = d.join("bad.csv");
    std::fs::write(
        &bad,
        "country_code,name,include_code,1950,1951,1952\n1,A,-1,40,41,42\n",
    )
    .unwrap();
    let r = std::process::Command::new(exe)
        .args(["check", "--e0"])
        .arg(&bad)
        .output()
        .unwrap();
    assert!(!r.status.success());
    assert!(String::from_utf8_lossy(&r.stdout).contains("PROBLEM"));
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn the_convergence_rules_run_their_loops() {
    let d = scratch("rules");
    let f = root().join("fixtures/synth_e0.csv");
    // bayesLife's iter = "auto": too few draws for Raftery-Lewis, so every loop continues
    let auto = format!(
        "[data]\nfemale = '{}'\nstart_year = 1905\npresent_year = 1958\n\
         [mcmc]\niter = \"auto\"\nthin = 1\nseed = 3\n\
         [mcmc.auto]\nmax_loops = 3\niter = 30\niter_incr = 10\nnr_chains = 2\nthin = 1\nburnin = 0\n",
        f.display()
    );
    let run = fit(settings(&d, &auto, &[]), &d.join("auto"), false, None).unwrap();
    let (_, m) = RunDir::open(&run).unwrap();
    assert_eq!(m.chains.len(), 2, "auto.conf's nr_chains");
    assert_eq!(m.chains[0].iter, 50, "30, then two continuations of 10");
    let conv = read(&run.join("convergence.csv"));
    assert_eq!(conv.lines().count(), 4, "{conv}");
    assert!(run.join("convergence.json").exists());
    // continue with auto: one more round of loops
    continue_run(&run, ContinueIter::Auto, None).unwrap();
    let (_, m) = RunDir::open(&run).unwrap();
    assert_eq!(m.chains[0].iter, 80, "three more continuations of 10");
    // MDMx's loop
    let mdmx = format!(
        "[data]\nfemale = '{}'\nstart_year = 1905\npresent_year = 1958\n\
         [mcmc]\nnr_chains = 2\niter = 40\nthin = 2\nseed = 3\nconvergence = \"mdmx\"\n\
         [mcmc.mdmx]\niter_incr = 20\nmax_loops = 2\ndiag_thin = 2\nburnin = 4\ncheck_year = 1970\n\
         [predict]\nend_year = 1980\nburnin = 4\n",
        f.display()
    );
    let run = fit(
        settings(&d, &mdmx, &["lower_bound"]),
        &d.join("mdmx"),
        false,
        None,
    )
    .unwrap();
    let rows = read(&run.join("convergence_mdmx.csv"));
    assert!(rows.starts_with("kind,loop,iter,name,rhat"));
    let (_, m) = RunDir::open(&run).unwrap();
    assert!([40, 60].contains(&m.chains[0].iter));
    std::fs::remove_dir_all(&d).unwrap();
}

/// The trajectories' summaries and every trajectory of one population and year, read back.
fn read_gz(p: &Path) -> String {
    use std::io::Read;
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut s)
        .unwrap();
    s
}

#[test]
fn trajectories_below_zero_in_the_year_before_the_last_are_nan_as_in_bayeslife() {
    // the synthetic file of fixtures/make_fixtures_negative.R: population 90099's e0 falls to
    // about 0.5 in 1958, so that many of its trajectories are below 0 in 1959
    let d = scratch("negative");
    let toml = format!(
        "[data]\nfemale = '{}'\nmale = '{}'\nstart_year = 1905\npresent_year = 1958\n\
         [mcmc]\nnr_chains = 1\niter = 200\nthin = 1\nseed = 5\n\
         [predict]\nend_year = 1960\nburnin = 100\nnr_traj = 40\n",
        root().join("fixtures/negative_e0.csv").display(),
        root().join("fixtures/negative_male_e0.csv").display()
    );
    let run = fit(settings(&d, &toml, &[]), &d.join("run"), false, None).unwrap();
    // the female prediction finishes: NaN in the last year only, the summaries without it
    let args = lifex_cli::predict::PredictArgs {
        no_male: true,
        trajectories: true,
        ..Default::default()
    };
    lifex_cli::predict::predict(&run, &args).unwrap();
    let (_, m) = RunDir::open(&run).unwrap();
    let step = m.steps.last().unwrap();
    let nan = step.details["nan_trajectory_years"].as_u64().unwrap();
    assert!(nan > 0 && nan < 40, "{nan} NaN years");
    assert!(step.notes.iter().any(|n| n.contains("NAs produced")));
    let traj = read_gz(&run.join("predictions/female/trajectories.csv.gz"));
    let na: Vec<&str> = traj.lines().filter(|l| l.ends_with(",NA")).collect();
    assert_eq!(na.len() as u64, nan);
    assert!(na.iter().all(|l| l.starts_with("90099,1960,")), "{na:?}");
    let q = read(&run.join("predictions/female/quantiles.csv"));
    let last: Vec<&str> = q.lines().filter(|l| l.starts_with("90099,1960,")).collect();
    assert_eq!(last.len(), 17);
    assert!(last.iter().all(|l| !l.ends_with(",NA")), "{last:?}");
    // the male projection from the stored trajectories stops at 90099's NaN years, as bayesLife's
    // does.  The gap model cannot be estimated on this file (its male e0 is a fixed share of the
    // female, so the gaps have no residuals), so it takes the estimates the R fixture gave
    // bayesLife's e0.jmale.predict.
    std::fs::write(
        run.join("gap.csv"),
        "name,value\neq1.(Intercept),0.5\neq1.e0.1953,-0.01\neq1.Gprev,0.9\neq1.e0,0.012\n\
         eq1.e0d75,-0.05\neq1.sigma,0.2\neq1.dof,4\neq1.n,0\neq2.Gprev,0.98\neq2.sigma,0.34\n\
         eq2.n,0\nref_year,1953\neq2.sigma_substituted,FALSE\n",
    )
    .unwrap();
    let e = lifex_cli::predict::gap_predict(&run, Some(5), &[])
        .unwrap_err()
        .to_string();
    assert!(e.contains("female e0 is NaN in population 90099"), "{e}");
    // the fix stops instead
    let fixed = lifex_cli::predict::PredictArgs {
        no_male: true,
        replace: true,
        fixes: vec!["stop_negative_e0".into()],
        ..Default::default()
    };
    let e = lifex_cli::predict::predict(&run, &fixed)
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("country 90099") && e.contains("outside the spread table"),
        "{e}"
    );
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn male_e0_ending_more_years_before_the_present_than_projected_stops_as_in_bayeslife() {
    // the files of fixtures/make_fixtures_male_imputation.R: 90002's male e0 ends in 1955, three
    // years before the present year, and the prediction projects two (1959, 1960); bayesLife's
    // male projection stops at 90002 ("missing value where TRUE/FALSE needed")
    let d = scratch("male-imputation");
    let toml = format!(
        "[data]\nfemale = '{}'\nmale = '{}'\nstart_year = 1905\npresent_year = 1958\n\
         [mcmc]\nnr_chains = 1\niter = 200\nthin = 1\nseed = 5\n\
         [predict]\nend_year = 1960\nburnin = 100\nnr_traj = 40\n",
        root().join("fixtures/synth_e0.csv").display(),
        root()
            .join("fixtures/male_imputation_male_e0.csv")
            .display()
    );
    let run = fit(settings(&d, &toml, &[]), &d.join("run"), false, None).unwrap();
    let args = lifex_cli::predict::PredictArgs {
        no_male: true,
        trajectories: true,
        ..Default::default()
    };
    lifex_cli::predict::predict(&run, &args).unwrap();
    // the estimates the R fixture gave bayesLife's e0.jmale.predict (male e0 a fixed share of
    // the female leaves the gap model nothing to estimate)
    std::fs::write(
        run.join("gap.csv"),
        "name,value\neq1.(Intercept),0.5\neq1.e0.1953,-0.01\neq1.Gprev,0.9\neq1.e0,0.012\n\
         eq1.e0d75,-0.05\neq1.sigma,0.2\neq1.dof,4\neq1.n,0\neq2.Gprev,0.98\neq2.sigma,0.34\n\
         eq2.n,0\nref_year,1953\neq2.sigma_substituted,FALSE\n",
    )
    .unwrap();
    let e = lifex_cli::predict::gap_predict(&run, Some(5), &[])
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("population 90002's male e0 ends 3 years before the present year")
            && e.contains("the 2 years the prediction projects")
            && e.contains("missing value where TRUE/FALSE needed")
            && e.contains("impute_male_beyond_projection"),
        "{e}"
    );
    assert!(!run.join("predictions/male").exists());
    // the fix fills every year, and the run records it
    lifex_cli::predict::gap_predict(&run, Some(5), &["impute_male_beyond_projection".into()])
        .unwrap();
    let q = read(&run.join("predictions/male/quantiles.csv"));
    let rows: Vec<&str> = q.lines().filter(|l| l.starts_with("90002,")).collect();
    assert_eq!(rows.len(), 3 * 17, "{rows:?}");
    assert!(rows.iter().all(|l| !l.ends_with(",NA")), "{rows:?}");
    let (_, m) = RunDir::open(&run).unwrap();
    let step = m.steps.last().unwrap();
    assert_eq!(
        step.details["fixes"],
        serde_json::json!(["impute_male_beyond_projection (bayesLife, not reported)"])
    );
    std::fs::remove_dir_all(&d).unwrap();
}
