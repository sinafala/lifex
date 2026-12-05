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
  `gap_ref_year`, `gap_min_e0d75`, `gap_eq2_sigma_fallback`, `extra_from_all_chains`,
  `raftery_skip_constant`, `mortcast_ax`, `mortcast_unreachable`; `--profile mdmx` sets the MDMx
  project's.
* `lifex --version` prints the version, the commit, the compiler, the target and the upstream
  versions mirrored (bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0).
* Documentation: `docs/guide.md`, `docs/formats.md`, `docs/fidelity.md`, `--help` for every
  command; an example run on wpp2019 in `examples/wpp2019/`.
* Release archives for macOS (Apple Silicon and Intel), Linux (x86_64) and Windows (x86_64), with
  `SHA256SUMS`.

### Changed

* `lifex mortcast` is faithful by default: a_x is MortCast's own (the mean over every year of the
  rates). The MDMx project's choice (the last year) is `--profile mdmx` or `--fix
  mortcast_ax=last`; `bench/mortcast_parity_all.sh` passes `--profile mdmx`.
* The development commands (`run-job`, `forecast-from-r`, `replay`, `check-prepared`, `prepare`,
  `mcmc`, `geweke`) are listed apart, after `--help`'s public commands. Their names, arguments and
  files are unchanged: on a wpp2019 job and on an R run of it, `run-job` and `forecast-from-r`
  write the same files, byte for byte, as before this release.

### Parity

lifex passes its parity checks against R bayesLife 5.3-1 (`docs/parity-report.md`): every
deterministic piece is exact on Apple Silicon; the sampler is R's transition kernel; lifex's own
runs differ from R's no more than R's runs with another seed differ from each other. New in this
release and tested against R: the populations of a run with include code 3 and the populations
the extra step processes; `e0.predict`'s quantiles, means and standard deviations (3,534 values,
bit-identical); `run.e0.mcmc.extra`'s choice of posterior draws.

### Systems tested

The tests (including the exact tests against R's fixtures) pass on macOS (Apple Silicon), Linux
(x86_64, Ubuntu) and Windows (x86_64) in continuous integration; the release workflow builds and
tests each released binary on its own system.
