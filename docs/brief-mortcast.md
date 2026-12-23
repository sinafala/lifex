# Brief: MortCast and the Raftery–Lewis diagnostic in lifex (a parallel branch)

This brief is self-contained. It is for an agent working beside the main lifex session, which is
porting R's `nlm` (the gap model) and will then run the WPP and US parity and write the parity
report. Your work is independent of that and merges into `main` when your CI is green.

## 1. What lifex is

lifex is a faithful Rust port of what the MDMx project uses of R's bayesLife 5.3-1 (the annual e0
model), its joint female–male gap model, and MortCast 2.8-0's `mortcast()`. Licence GPL-3 (a
derivative of GPL code). Repository `~/Documents/GitHub/lifex`, remote `sinafala/lifex`,
**private until its first release: never make it public, never change its visibility** (it is public since 23 December 2026).

Read first: `README.md`, `docs/phase-1.md`, `docs/phase-2.md`, `docs/upstream-issues.md`, and the
scoping study in MDMx, `~/Documents/GitHub/MDMx/work/rust-scoping/report.md` (§3.7 MortCast,
§6 validation, the appendix on package sources).

## 2. Your task, in order

### A. MortCast (first)

Port exactly what MDMx's `R/mortcast_schedules.R` (in the MDMx repository; read it) calls:

* `lileecarter.estimate(mxM, mxF, nx = 1, ax.index = ncol(mx))`: the coherent Lee–Carter
  parameters (Li and Lee 2005): a_x per sex (here from the last column; also the default, the mean
  over all columns), the shared b_x, k_t, the ultimate b_x used by the rotation, and whatever else
  `mortcast()` reads from the returned object.
* `mortcast(e0m, e0f, lc, rotate = TRUE)` with every other argument at its default: for each
  forecast year, the rotated b_x (Li, Lee and Gerland 2013) and the k whose life expectancy, in
  MortCast's own single-year life table, is the target e0, found by MortCast's bisection; the
  returned `mx` (ages × years) per sex, and anything else it returns that MDMx could use.
* The life table and bisection in MortCast's C code (`src/functions.c`: `LC`, `LCEoKtC` and the
  life-table helpers they call): a_0 (Andreev–Kingkade), the open age extended to 130, and so on.
  Port the single-year (nx = 1) path first; the abridged (nx = 5) path only if it is small.
* The four reported MortCast issues as **named options**, the faithful behaviour the default:
  [MortCast #6](https://github.com/PPgp/MortCast/issues/6) (documentation only: a_x's default, the
  own-life-table target; document, no option needed),
  [#7](https://github.com/PPgp/MortCast/issues/7) (an unreachable target: by default reproduce the
  ceiling; the option returns the shortfall per year, as the scoping report's §7 (Architecture) asks; MDMx's
  `docs/bayeslife-issues.md` BL-22),
  [#8](https://github.com/PPgp/MortCast/issues/8) (`life.table()`'s `abridged = TRUE` default on
  single-year rates; only if you port `life.table()`),
  [#9](https://github.com/PPgp/MortCast/issues/9) (a zero or missing rate: lifex returns a clear
  error naming the cell; the default may not crash with a meaningless message, but must refuse the
  same inputs R refuses).
  Link the issue in the doc comment of the code concerned, and update those four rows of
  `docs/upstream-issues.md`.

Module boundaries (new files; see §4 for the shared ones):
* `crates/core/src/mortcast.rs` (and, if it is clearer, `crates/core/src/lifetable.rs` for the
  life table). Pure computation, no input or output, `f64` throughout, no new crates unless you
  can justify one.
* `crates/io`: a reader for the inputs of `R/mortcast_schedules.R` (`rates.csv`: pop, sex, year,
  age, mx; `e0.csv`: pop, year, female, male) and a writer of its `mx.csv` (pop, sex, year, age,
  mx), in a new file `crates/io/src/mortcast.rs` re-exported from `lib.rs`.
* `crates/cli`: a subcommand `mortcast` (work folder in, `mx.csv` out, the same layout as MDMx's R
  script, with `--rotate`, `--ax-index last|mean` and the issue options as flags), in a new file
  `crates/cli/src/mortcast_cmd.rs`, with only the enum variant and the match arm added to
  `main.rs`.

### B. The Raftery–Lewis diagnostic (second)

MDMx's driver (`R/bayeslife_forecast.R`, lines 190–245; read them) calls bayesLife's
`e0.diagnose(sim.dir, thin = cfg$diag_thin, burnin = cfg$burnin, ...)` and records
`raftery_ok` (`rl$status[["green"]]`), `raftery_iter_needed` (`rl$iter.needed`) and a note when it
fails. Port:
* `coda::raftery.diag` (coda 0.19-4.1, the installed version) exactly: the dichotomisation, the
  thinning search, the burn-in and the required length, the dependence factor, the error for too
  few draws.
* bayesTFR 7.4-5's wrapper as `e0.diagnose` uses it (`e0.raftery.diag`, `.do.diagnose` or whatever
  the code calls: which parameters, which quantiles and precision, the thinning, how
  `iter.needed` and the green/red status are derived, the "auto" behaviour), reading the stored
  chains of `mcmc::Draws` (world parameters in `mcmc::WORLD_NAMES` order, countries in
  `COUNTRY_NAMES` order; `Draws::countries[d * C + c]`).
* [bayesTFR #15](https://github.com/PPgp/bayesTFR/issues/15) as a named option: by default the same
  failure as R (an error MDMx records as "could not be computed"); the option skips constant
  parameters and reports short chains cleanly. Update that row of `docs/upstream-issues.md`.

Module: a new `crates/core/src/raftery.rs`. Do **not** edit `diagnostics.rs`, `crates/cli/src/job.rs`
or `forecast.rs`: the main session wires your function into the job runner's `diagnostics.csv`.
Give it a signature that takes the chains as slices of `Draws` plus the burn-in and thinning in
iterations, and returns per parameter the R-L results and the overall `iter_needed` and status.

### C. HMD parity for MortCast (third, local only)

On all 48 HMD runs of MDMx's chapter 12, MortCast in lifex against R's MortCast on the same inputs.
This runs locally and stays local (§3). A route that needs no MDMx code changes:
1. Write `bench/mortcast_inputs.py` (or `.R`) that rebuilds each run's MortCast inputs (`rates.csv`,
   `e0.csv`) as `mdmx.bayeslife.schedules` builds them for its **first** call (read that function in
   `~/Documents/GitHub/MDMx/src/mdmx/bayeslife.py`; the smoothed rates and the jobs come from the
   companion's artefact store, the medians from the `evaluation_bl_*` artefacts). Read the store
   only through `mdmx.artifacts.load` with `MDMX_PROJECT=companion`; never call `stage` or `save`.
   Set `MDMX_SCRATCH` to a folder under `MDMx/work/lifex/mortcast/` if anything you call writes
   scratch files.
2. Run MDMx's own `R/mortcast_schedules.R` on each input folder (`Rscript --vanilla
   <MDMx>/R/mortcast_schedules.R <folder>`, settings.json `{"rotate": true}`): it writes only into
   the folder you give it, under `MDMx/work/lifex/mortcast/`.
3. Run `lifex mortcast` on the same folders and compare (a `bench/compare_mortcast.R` or `.py` that
   writes a summary CSV of the largest absolute and relative differences per run and sex, and the
   count of cells beyond 1e-12).
Then, if time allows, a few WPP runs the same way (the WPP book's store is in the worktree
`~/Documents/GitHub/MDMx-wpp`; read only).

## 3. Data rules (hard)

* **No HMD data, ever, in the lifex repository or on GitHub**: no files from MDMx's `work/` or
  `raw/`, and no values derived from them in fixtures, tests, docs or commit messages. HMD asks
  that its data not be redistributed. HMD-based parity runs locally, reads from the MDMx path at
  run time, and writes only under `~/Documents/GitHub/MDMx/work/lifex/mortcast/`. Its results may
  be summarised (largest differences, counts) in a local report there, with no data values in the
  repository.
* Likewise no WPP files from MDMx's `raw/` or stores, and nothing from UNAIDS.
* **Public test data for the repository:** bayesLife's bundled `wpp2019` package (CC BY 3.0 IGO;
  `fixtures/README.md` shows how to attribute it; it has five-year abridged `mxM`/`mxF` and e0),
  MortCast's own bundled data (`MLT1Ylookup`, single-year model life tables, and `MLTlookup`;
  check their documented source and say it in `fixtures/README.md`), and synthetic schedules made
  in the fixture script with fixed formulas or fixed seeds (for example Gompertz–Makeham with a
  child component, drifting over years, female below male). Single-year inputs for the nx = 1
  path will most likely be synthetic or from `MLT1Ylookup`.
* **MDMx:** do not edit anything in `~/Documents/GitHub/MDMx` except under `work/lifex/` (create
  `work/lifex/mortcast/`). Do not touch MDMx's git. Do not edit MDMx's R scripts; run them.
* **The Mac is shared** with other agents' renders and the main lifex session. Keep long R or Rust
  runs moderate: at most 2 cores for you (the main session uses the rest), in the background, logs
  to files under `work/lifex/mortcast/logs/`, and check `uptime` before starting anything long.
  Do not use the M4.

## 4. Git and the shared files

* Work in your own worktree and branch, created from the current `main`:
  `git -C ~/Documents/GitHub/lifex worktree add ../lifex-mortcast -b mortcast main`.
  Never commit to `main`, never merge, never rebase `main`. The main session merges your branch.
* Commit often, with clear messages ending with
  `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
* Push your branch (`git push -u origin mortcast`); CI runs on every push. Before each push run
  locally: `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings`,
  `cargo test --workspace`. After the push, watch CI (`gh run list --branch mortcast`,
  `gh run watch <id>`) and fix it until macOS, Linux and Windows are all green.
* Shared files you may touch, minimally: `crates/core/src/lib.rs` (add `pub mod` lines and their
  one-line descriptions in the module list), `crates/io/src/lib.rs` (one `mod`/`pub use`),
  `crates/cli/src/main.rs` (one enum variant, one match arm, one `mod` line),
  `docs/upstream-issues.md` (the MortCast and bayesTFR #15 rows only), `fixtures/README.md` (your
  data sources), `bench/README.md` (your scripts). Everything else of yours goes in new files.
* Do not touch: `gap.rs`, `job.rs`, `diagnostics.rs`, `forecast.rs`, `mcmc.rs`, `projection.rs`,
  `extra.rs`, `samplers.rs`, `rrng.rs`, `fixtures/make_fixtures.R` and its outputs, `README.md`,
  `docs/phase-*.md`, the CI workflow, `Cargo.toml` (ask through your final report if you need a
  workspace dependency).

## 5. Conventions

* Toolchain: Rust 1.100.1, pinned by `rust-toolchain.toml`; put `~/.cargo/bin` on `PATH`
  (`export PATH="$HOME/.cargo/bin:$PATH"`). R 4.5.3 with MortCast 2.8-0, bayesLife 5.3-1,
  bayesTFR 7.4-5, coda 0.19-4.1, wpp2019 1.1-1 (check `packageVersion` in each fixture script and
  stop if they differ). The CRAN source of MortCast 2.8-0, bayesLife, bayesTFR and snowFT is in
  `~/Documents/GitHub/MDMx/work/rust-scoping/src/` (read only, never build or run it); coda's
  source you fetch from CRAN into your scratch folder.
* Code style: as the existing modules (read `gap.rs` and `projection.rs` for the pattern). Doc
  comments say what R function each Rust function ports, with the file and function name in the
  package, and any place where lifex differs. `thiserror` enums for errors; never panic on bad
  input; never swallow an error.
* Faithful by default: the default reproduces the package as published, including its bugs; a fix
  is a named option (a field of an options struct or a CLI flag) linked to the issue.
* Floating point: R's arm64 build is compiled by clang, which fuses `a * b + c` into one
  multiply-add inside C expressions (`-ffp-contract=on`). To agree bit for bit on Apple Silicon,
  write those expressions with `f64::mul_add` where the C source has them (see `rrng.rs`'s
  `horner_fma` and the `FUSED` constant in `samplers.rs` for how the main session did it for R's
  generators). R's `log`, `exp` and `pow` come from the system's libm; on Windows and Linux they
  can differ by an ulp, so tests that compare to R allow 1e-14 relative off Apple Silicon (see the
  `cfg` pattern in `crates/core/tests/replay_rng.rs`). Matrix products in R go through R's BLAS:
  check `sessionInfo()` (reference BLAS or Accelerate) and reproduce the order of summation it
  uses where it matters.
* R parses numbers beyond 15 significant digits inexactly on arm64: write any **input** R reads
  with `%.15g`, and every **output** R writes with `%.17g` (the helper `write_fixture` in
  `fixtures/make_fixtures.R` shows how; copy it, do not edit that file).

## 6. The test pattern for exact parity

* A fixture script of your own, `fixtures/make_fixtures_mortcast.R` (and
  `fixtures/make_fixtures_raftery.R`), run from the repository root with
  `Rscript --vanilla fixtures/make_fixtures_mortcast.R`, writing CSV files prefixed `mortcast_` (and
  `raftery_`) with 17 significant digits, and its own `sessionInfo` file
  (`fixtures/sessionInfo_mortcast.txt`).
* Rust tests in new files `crates/core/tests/mortcast.rs` (and `raftery.rs`), reading the fixtures
  with the helpers in `crates/core/tests/common/mod.rs` (`load`, `num`, `rel_diff`, `MaxDiff`;
  read it; add to it only in a new file if you need more).
* Cover every piece separately and then end to end: the life table at fixed rates (e0, a_0, the
  open interval), the Lee–Carter estimate (a_x both ways, b_x, k_t), the ultimate b_x and the
  rotated b_x at a grid of e0, the bisection's k and the final mx for each year, an unreachable
  target (#7), a zero rate (#9); for Raftery–Lewis, `raftery.diag` on fixed series (AR(1) with
  several dependences, a constant series, a series too short) and the bayesTFR wrapper on a short
  wpp2019 chain run in the fixture script.
* Tolerances: identical, or within a stated relative tolerance of at most 1e-12, printed by the
  test (as `crates/core/tests/exact.rs` prints its maxima). A bisection step that flips because of
  an ulp is a finding to report, not a reason to loosen a tolerance.
* Each test prints its largest difference; the summary of all of them goes into your report.

## 7. What to report (in your final message)

The commits on `mortcast`, its CI run (green on all three platforms), what is ported and what is
not, the exact-test maxima, the HMD parity summary (no data values), anything in MortCast or coda
that looked wrong (to add to the issue list for Sam), and anything you need from the main session.
