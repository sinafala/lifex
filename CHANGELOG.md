# Changelog

All notable changes to lifex are recorded here, in the style of
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). lifex uses semantic versions: below 1.0,
a change to the command line, the settings file's keys or an output file raises the minor
version. Each release says what changed, its parity with R and the systems it was tested on.

## [0.1.1] - 2026-12-06

A release of the documentation and the packaging for users of lifexR and of the program; no
computed result changes (the wpp2019 example writes the same files, byte for byte, run times
apart).

### Added

* **lifexR's packages on the releases page**, beside the program's archives: binary packages for
  macOS on Apple Silicon for R 4.5 and R 4.6 (`lifexR_0.1.1_R-4.5_arm64.tgz`,
  `lifexR_0.1.1_R-4.6_arm64.tgz`), which install without Rust, and the source package
  (`lifexR_0.1.1.tar.gz`), in `SHA256SUMS` with the archives. lifexR is tested with R 4.5.3 and
  R 4.6.2 (`.github/workflows/lifexR.yml` checks it under both on a release tag and keeps the
  packages).
* **`THIRD-PARTY-LICENSES.md`** in the archives, and `THIRD-PARTY-LICENSES` in lifexR: the Rust
  crates the binaries are built from, each with its version and licence and the text of every
  licence file it ships (`tools/third_party_licenses.py`; CI checks they are up to date).
* `docs/overview.md`, lifex and lifexR on one page, and `docs/performance.md`, bayesLife, lifexR
  and the program compared on wpp2019 at bayesLife's default length, with the scripts that make
  it (`bench/perf_*.R`, `bench/perf_*.sh`); both are in the archives.
* `CITATION.cff` names the papers that describe bayesLife's and MortCast's methods;
  `citation("lifexR")` gives lifexR, bayesLife and bayesLife's two papers. lifexR's DESCRIPTION has
  `URL` and `BugReports`, and its start-up message the address for reports.

### Changed

* The documents no longer say that the release is still to come, and the README has a section
  for R users. lifexR's help for `e0.predict` says what happens to a trajectory that falls below
  e0 0, as the rest of the documentation does; its README says how to tell a lifexR run apart,
  which versions of bayesLife it works with, and two bayesLife behaviours that users meet on short
  runs.
* The fixes are described as what they are: most repair a published behaviour that stops a run or
  leaves a value missing; three (`stop_negative_e0`, `gap_ref_year`, `mortcast_ax`) are
  alternatives to a choice the published model makes on purpose (`docs/fidelity.md`, section 3).
  Their names do not change.
* The behaviours of bayesLife found since the issues of 3 and 4 December are marked "not reported
  yet", and an untested reading of bayesLife's code is marked as one.

## [0.1.0] - 2026-12-06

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
  (`.github/workflows/lifexR.yml`). In this release it is in the repository only; its packages are
  on the releases page from 0.1.1.
* `CITATION.cff` and `NOTICE`; the README names the authors and the copyright holders of the code
  lifex ports: bayesLife, bayesTFR, MortCast, hett's `tlm`, coda's diagnostics, R's own code
  (`nmath`, the random number generators, `nlm`, `lm.fit`'s LINPACK routines, `ar.yw`) and the
  reference BLAS routines R ships, whose licence (LAPACK's modified BSD licence) `NOTICE`
  reproduces. lifexR's `DESCRIPTION` lists them as copyright holders and its `inst/COPYRIGHTS`
  repeats the notice, since its source package contains lifex-core. Samuel J. Clark is lifexR's
  author, maintainer and copyright holder (R's roles `aut`, `cre`, `cph`), as in lifex's README.

### Changed during development

The changes made before this first release, which no user of a release saw, are recorded in the
repository's `docs/phase-1.md` to `docs/phase-3.md` and `docs/fidelity.md`: among them, a female
trajectory below e0 0 in the year before its last and male e0 imputed beyond the projection are
now handled as bayesLife handles them, with the earlier behaviours kept as the fixes
`stop_negative_e0` and `impute_male_beyond_projection`, and a run continued in steps (by `lifex
continue`, or by lifexR with lifex's streams) equals a run without a stop, bit for bit.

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
