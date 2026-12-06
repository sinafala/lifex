# Changelog

All notable changes to lifex are recorded here, in the style of
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). lifex uses semantic versions: below 1.0,
a change to the command line, the settings file's keys or an output file raises the minor
version. Each release says what changed, its parity with R and the systems it was tested on.

## [0.1.0] - unreleased

The first release for users other than the MDMx project.

### Added

* **The program's public commands**, on a run folder, following bayesLife's functions: `run` (a
  whole run from one TOML file), `fit` (`run.e0.mcmc`), `continue` (`continue.e0.mcmc`), `extra`
  (`run.e0.mcmc.extra`), `diagnose` (`e0.diagnose`), `predict` (`e0.predict` with the male
  projection), `gap estimate` and `gap predict` (`e0.jmale.estimate`, `e0.jmale.predict`),
  `mortcast` and `check` (what bayesLife's preparation would do with an e0 file).
* **A settings file** (TOML) with bayesLife's defaults: the data, the sampler (with the
  convergence rules `none`, `bayeslife-auto` (bayesLife's `iter = "auto"`) and `mdmx`),
  `mcmc_options` by `e0mcmc.options()`'s names, the extra step, the prediction, the gap model, the
  diagnosis, the fixes and a profile. A misspelt key is an error.
* **Inputs** in bayesLife's `my.e0.file` layout or a long CSV; male e0; per-country bounds in the
  layout of `country.overwrites`; supplemental data. Include code 3 is left out unless
  `include_hiv_countries = true`, as in bayesLife.
* **The run folder**: `manifest.json` (lifex's version and commit, the compiler and system, every
  setting and fix, the seeds, the inputs' SHA-256, each step and its time), copies of the inputs,
  the populations and prepared data, each chain's draws and state (a continued chain goes on
  exactly as without a stop), the diagnostics, the gap model's estimates, and the predictions
  (bayesLife's 17 quantiles, means and standard deviations; every trajectory on request).
* **Named fixes**, each off by default and tied to its upstream issue: `lower_bound`,
  `stop_negative_e0`, `gap_ref_year`, `gap_min_e0d75`, `gap_eq2_sigma_fallback`,
  `impute_male_beyond_projection`, `extra_from_all_chains`, `raftery_skip_constant`,
  `mortcast_ax`, `mortcast_unreachable`; `--profile mdmx` sets the MDMx project's.
* `lifex --version` prints the version, the commit, the compiler, the target and the upstream
  versions mirrored (bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0).
* Documentation: `docs/guide.md`, `docs/formats.md`, `docs/fidelity.md`, `--help` for every
  command; an example run on wpp2019 in `examples/wpp2019/`.
* Release archives for macOS (Apple Silicon and Intel), Linux (x86_64) and Windows (x86_64), with
  `SHA256SUMS`, the licence, the copyright notice (`NOTICE`) and `CITATION.cff`.
* **lifexR** (`r/lifexR/`, its own version 0.1.0): an R package that runs scripts written for
  bayesLife's annual model with lifex doing the computing, bayesLife's own R code reading the
  inputs and writing the outputs; built with extendr on the Mac and checked in its own workflow
  (`.github/workflows/lifexR.yml`). It is in the repository (not in the release archives), with its
record, `docs/phase-3.md`, for developers.
* `CITATION.cff` and `NOTICE`; the README names the authors and the copyright holders of the code
  lifex ports: bayesLife, bayesTFR, MortCast, hett's `tlm`, coda's diagnostics, R's own code
  (`nmath`, the random number generators, `nlm`, `lm.fit`'s LINPACK routines, `ar.yw`) and the
  reference BLAS routines R ships, whose licence (LAPACK's modified BSD licence) `NOTICE`
  reproduces. lifexR's `DESCRIPTION` lists them as copyright holders and its `inst/COPYRIGHTS`
  repeats the notice, since its source package contains lifex-core. Samuel J. Clark is lifexR's
  author, maintainer and copyright holder (R's roles `aut`, `cre`, `cph`), as in lifex's README.

### Changed

* **A female trajectory that falls below e0 0 in the year before its last projected year** is NaN
  in its last year, as in bayesLife, and the prediction goes on: lifex warns "NAs produced",
  counts the years (`nan_trajectory_years` in the manifest), writes them as `NA` and leaves them
  out of the quantiles, means and standard deviations (bayesLife's `na.rm = TRUE`); the male
  projection then stops at that population, as bayesLife's does; lifexR lets bayesLife's own step
  raise that error (message and call, its `if` on the female year), with R's generator where
  bayesLife leaves it. lifex used to stop the female prediction there; that is now the fix
  `stop_negative_e0`. A trajectory below 0 in an earlier year still stops the prediction, as in
  bayesLife. In the library, `BoundCounts` has a field `nan`, `TrajectorySettings` a field
  `stop_negative_e0`, `project_female_with` takes the settings whole, and `GapError::FemaleNaN` is
  the male projection's stop. No estimate of a run without such trajectories moves.
* **A population whose male e0 ends more years before the present year than the prediction
  projects** stops the male projection, as in bayesLife, whose `.do.jmale.predict` weights the
  male years it fills before the present year by a vector with one value per projected year (NA
  beyond it). lifex used to fill every such year and go on; that is now the fix
  `impute_male_beyond_projection`, which gives the same files as before, byte for byte. lifexR,
  which gave that population NaN male trajectories and went on, now raises bayesLife's error
  (message and call); with the fix it fills every year as lifex does. In the library,
  `GapOptions` has a field `impute_male_beyond_projection` and `GapError::ImputedBeyondProjection`
  is the stop. No estimate of a run without such a population moves (the wpp2019 example writes
  the same files, byte for byte, run times apart).
* `lifex mortcast` is faithful by default: a_x is MortCast's own (the mean over every year of the
  rates). The MDMx project's choice (the last year) is `--profile mdmx` or `--fix
  mortcast_ax=last`; the repository's `bench/mortcast_parity_all.sh` passes `--profile mdmx`.
* The development commands (`run-job`, `forecast-from-r`, `replay`, `check-prepared`, `prepare`,
  `mcmc`, `geweke`) are listed apart, after `--help`'s public commands. Their names, arguments and
  files are unchanged: on a wpp2019 job and on an R run of it, `run-job` and `forecast-from-r`
  write the same files, byte for byte, as before this release.
* **`manifest.json` records the values in force** (`docs/formats.md`, section 2.1): all 59
  `[mcmc_options]` by name (bayesLife's defaults with the settings file's), the e0 file's layout,
  the prediction's seed and the `mdmx` rule's check year and burn-in. `threads` and `[predict]
  nr_traj` stay as given (the second's default depends on the chains when predicting; each
  prediction records the number used). Nothing computed changes: the wpp2019 example writes the
  same files, byte for byte (run times apart), and a run folder made before reads as before.
* **`lifex diagnose` exits with status 1 when Raftery-Lewis cannot be computed**, as bayesLife's
  `e0.diagnose` stops with an error, after writing `convergence.json` (status `error`) and the
  step; the message gives each chain's draws after the burn-in and thinning, the 600 Raftery-Lewis
  needs, and what to do. `lifex run` still goes on to the prediction, as bayesLife's automatic run
  does.
* **A command's `--fix` takes only the fixes that act there** (`predict`, `gap estimate`, `gap
  predict`, `diagnose`, `extra`, `mortcast`; `docs/guide.md`, section 9, lists them), and refuses
  another with a message that says where it acts; `run` and `fit` take every fix, which stays in
  force for the run's later commands. `lifex extra` takes `--fix extra_from_all_chains`, which
  before could only be given to `fit` or `run`. Each command's `--help` lists its fixes.
* **lifexR: a run continued in steps with lifex's streams is one run without a stop.** At the end
  of each chain lifexR writes where its streams stand to `lifexR-streams.json`, beside bayesLife's
  files (which do not change), and `continue.e0.mcmc` goes on with them when they match the chain
  as bayesLife stored it: every stored draw is the unbroken run's, in any R session, on any number
  of threads and with `chain.ids`. Without a matching state (a run that bayesLife made or
  advanced, an older lifexR's run, a step with `rng = "R"`, a call stopped part way) a
  continuation starts new streams from R's generator, as before, and `lifexR.json` records it.
  With `rng = "R"` nothing changes. In the library, `StreamPositions`, `ChainRng::positions` and
  `set_positions`, and `ChainRunner::resume_at` and `positions`; `lifex continue` uses them for
  its `state.json`, whose format does not change. Runs without a stop do not change.
* `lifex fit` says when per-country bounds are in force: the populations and bounds they change,
  and the rows it ignores because their population is not in the run.
* An unknown name in `[mcmc_options]` is refused with a pointer to the 59 names in
  `docs/formats.md`, section 1.4.
* The guide: what happens to a trajectory that falls below e0 0, in one place (section 6); what
  bayesLife issue #8 does to the diagnostics and to bayesLife's convergence rule, and the `mdmx`
  rule around it (section 7); the settings block with defaults only and an example apart (section
  5); that the first two ways to install wait for the release (section 2); that `predict` runs on
  one thread; why the example's present-year quantiles are equal. `docs/formats.md` says which
  burn-in and thinning `diagnostics.csv` uses and why lambda_k's row is `Inf`, 0 and `NA`. The
  shipped documents say which files they name are in the repository only, for developers.

### Fixed

* **A run continued in steps now equals a run without a stop, bit for bit.** `lifex continue`
  read a chain's state back from `chains/<k>/state.json` with serde_json's default parser, which
  reads about one double in ten one unit in the last place away, so a continued run drifted from
  an unbroken one in the last bits (found by the independent check: wpp2019, 3 chains, 30,000
  iterations against 20,000 + 10,000, from iteration 20,010 on). lifex now reads its JSON files
  exactly (serde_json's `float_roundtrip`); the same case gives identical draws in every chain.
  Runs without a stop do not change.
* **An infinite value in `[mcmc_options]`** (a bound such as `"Triangle.prior.up" = [inf, inf,
  inf, inf]`, which bayesLife allows) was written to `manifest.json` as `null`, so every later
  command on the run failed to read it; it is now written as `"Inf"`.

### Parity

lifex passes its parity checks against R bayesLife 5.3-1 (`docs/parity-report.md`): every
deterministic piece is exact on Apple Silicon; the sampler is R's transition kernel; lifex's own
runs differ from R's no more than R's runs with another seed differ from each other. New in this
release and tested against R: the populations of a run with include code 3 and the populations
the extra step processes; `e0.predict`'s quantiles, means and standard deviations (3,534 values,
bit-identical); `run.e0.mcmc.extra`'s choice of posterior draws; trajectories that fall below e0
0 (the repository's `fixtures/make_fixtures_negative.R`: 60 streams of bayesLife's generator, and an
`e0.predict` with 17 NaN years whose 1,050 trajectory values and 399 summaries are bit-identical
to R's, its male projection stopping at the same population); male e0 that ends more years
before the present year than projected (`fixtures/make_fixtures_male_imputation.R`: the stop at
the same population, and with the fix 900 male trajectory values bit-identical to bayesLife's
with its weights extended to every year it fills).

### Systems tested

The tests (including the exact tests against R's fixtures) pass on macOS (Apple Silicon), Linux
(x86_64, Ubuntu) and Windows (x86_64) in continuous integration; the release workflow builds and
tests each released binary on its own system.
