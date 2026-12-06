# Packaging lifex and lifexR: the plan

5 December 2026. This is a design, not code. It says how lifex becomes a program that people other
than MDMx can install and use, how MDMx will call it, and how an R package, **lifexR**, lets people
who use bayesLife from R run their scripts on lifex. Each part gives the options, a recommendation
and the cost in weeks of agent-assisted work (Claude Code writing, Sam deciding). The costs are
estimates. What I verified, and what comes from memory, is listed in section 9.

The plan applies if lifex passes its parity checks (`docs/parity-report.md`, being finished on
`main`). Hana Ševčíková, bayesLife's maintainer, will be shown lifex and lifexR when both are done,
with a performance report.

## 1. Summary

**One finding shapes the design** (read in bayesLife 5.3-1's source). bayesLife's R code reads the
data, builds the run's `meta`, draws the starting values, stores the draws and writes every output
file. Almost all of the computing happens in three loops: the MCMC sweep, the e0 trajectories and
the gap model (with its male trajectories). bayesLife even has a hook for the first:
`run.e0.mcmc` and `continue.e0.mcmc` call the sampler named in `mcmc.options$estimation.function`.
So lifexR keeps bayesLife's own R code for everything except those loops, and calls lifex, compiled
into the package, for the loops. lifexR then takes bayesLife's inputs and writes bayesLife's outputs
by bayesLife's own operations, and bayesLife's readers, plots and tables work on lifexR's runs
unchanged, because they are bayesLife's runs in every respect but who did the arithmetic.

**Recommendations, in brief.**

* **lifex, the program.** Release binaries for macOS (arm64, x86_64), Linux (x86_64) and Windows
  (x86_64) from a GitHub Actions workflow, and `cargo install` from the repository; crates.io later.
  One command, `lifex run`, does a whole run from a TOML file; verbs (`fit`, `continue`, `extra`,
  `predict`, `gap`, `diagnose`, `mortcast`) do the steps. Input in bayesLife's `my.e0.file` layout
  (the same file runs in R bayesLife, so a user can check lifex on their own data) or a long CSV.
  Output as CSV with a JSON manifest. Faithful by default; each fix is a named option tied to its
  upstream issue, and `--profile mdmx` sets MDMx's set. MDMx calls the program across a process
  boundary only, as it calls `Rscript` now.
* **lifexR, the R package.** Built with extendr on the Mac; it depends on bayesLife, and
  `library(lifexR)` attaches bayesLife and masks seven functions (`run.e0.mcmc`,
  `continue.e0.mcmc`, `run.e0.mcmc.extra`, `e0.predict`, `e0.predict.extra`, `e0.jmale.estimate`,
  `e0.jmale.predict`) with versions of the same name and arguments. The other 69 exports stay
  bayesLife's. The annual model only: `annual = FALSE` stops with a clear error. lifex's own random
  streams by default; bayesLife's random numbers, giving bayesLife's results for the same seed, as an
  option for sequential runs only (about 2 to 3 days of work, because lifex already has the pieces);
  parallel runs are not reproduced. MortCast is left out of lifexR.
* **Estimate.** About 9.5 to 12 weeks of agent-assisted work in four phases (lifex 0.1, MDMx on
  lifex, lifexR 0.1, the package for Hana), or 6 to 8 weeks of calendar time with the lifex and
  lifexR phases run side by side. Sam's time: about a day per phase.
* **No decision is open.** Sam settled the last four the same day (section 2): options lifexR has
  not ported fall back to bayesLife's own code for that step; lifexR lives in the lifex repository;
  Hana receives a private release first and lifex goes public after her view; MDMx uses lifex for
  new runs only. The questions for Hana are kept as a list for later (section 8). Building starts
  only after the parity verdict.

## 2. Settled

| Decision | Source |
|---|---|
| If the parity checks pass, lifex is packaged to be used on its own, and MDMx uses it instead of R bayesLife in future runs. | Sam, 2026-12-05 |
| An R wrapper lets lifex be used exactly like bayesLife from R: a literal swap-in for people who use R code. | Sam, 2026-12-05 |
| **The five-year model: not now.** lifexR covers the annual model. `annual = FALSE` is not supported and stops with a clear error (section 5.4). The five-year model is for Hana, if she wants to do it. | Sam, 2026-12-05 |
| **Same seed, same results:** Sam is not worried about that level of replication. Do it only if it is little extra work; if reproducing parallel runs (snowFT, L'Ecuyer streams) is costly, make it sequential-only or leave it out. Applied in section 5.5: sequential only, as an option. | Sam, 2026-12-05 |
| **bayesLife's formats: yes.** lifexR takes the same inputs and writes the same outputs, by the same input and output operations, so that bayesLife's own reading, plotting and table functions work on lifexR's runs. | Sam, 2026-12-05 |
| **The build:** whatever is easiest on a Mac. For now lifexR is only for Sam and Hana, both on Macs; CRAN-ability and Windows are not requirements yet and are noted as later work. | Sam, 2026-12-05 |
| **Names:** **lifexR** for the R wrapper, **lifex** for the plain Rust package. | Sam, 2026-12-05 |
| GPL-3 throughout (lifex is a translation of GPL-3 code). MDMx (PolyForm Noncommercial) calls lifex only as a separate program, never linked or imported. | MDMx's CLAUDE.md, row Licence; the scoping report, section 8 |
| Faithful by default: lifex reproduces bayesLife 5.3-1, bayesTFR 7.4-5 and MortCast 2.8-0 as published; MDMx's fixes are named options. | `docs/upstream-issues.md` |
| No data from the HMD, WPP (raw files) or UNAIDS, nor values derived from them, in the repository; the public test data are bayesLife's bundled `wpp2019`. | `README.md` |
| **Options lifexR has not ported** within the annual model (`e0.jmale.estimate` without estimated degrees of freedom, with other starting values or with `constant.gap.eq2 = FALSE`; `e0.jmale.predict` with `resample.outrange = FALSE`): lifexR falls back to bayesLife's own R code for that step, with a one-line message. The results are bayesLife's; only that step is slower. The five-year model stays an error. | Sam, 2026-12-05 |
| **lifexR's home:** inside the lifex repository, as `r/lifexR/` (versions in step, one CI). | Sam, 2026-12-05 |
| **Hana:** a private release first (the Mac binaries, the source packages, the performance report and a one-page note). lifex goes public only after her view. Her Mac (Apple Silicon or Intel) and her R version are still to be found out. | Sam, 2026-12-05 |
| **MDMx's comparator of record:** lifex for new runs only. Existing records stay R bayesLife's (lifex reproduces their forecasts exactly from their chains), and the text (CLAUDE.md row D2, the articles) is revised when the first lifex run enters a record. | Sam, 2026-12-05 |
| **Building starts only after the parity verdict**, when the coordinator says so. | Sam, 2026-12-05 |

## 3. What exists (at `7d1d791`)

* `lifex-core`: the annual female e0 model (the sweep in bayesLife's order, two kernels: `Exact` in
  bayesLife's C order and `Fast`), continuation (`ChainRunner::advance`), the added populations
  (`extra`), the female projection with an optional lower bound, the gap model (hett's `tlm` with
  R's `nlm` and LINPACK least squares), the male projection, MDMx's final forecast, coda's R-hat and
  effective size, Raftery-Lewis and `e0.diagnose`, MortCast's `mortcast()` and life tables, and R's
  generators (`rrng`, the replay mode). Its options are `Options::annual()`, bayesLife's annual
  defaults written as constants; `Model::from_data` takes prepared country data directly.
* `lifex-io`: e0 files in bayesLife's `my.e0.file` layout, R's chains, MortCast's work folders.
* `lifex-cli` (the `lifex` program): `prepare`, `check-prepared`, `mcmc`, `replay`,
  `forecast-from-r`, `run-job` (one of MDMx's runs, from MDMx's `settings.json`), `mortcast`,
  `geweke`. These are development and MDMx commands; none is yet meant for other users.
* CI on macOS, Linux and Windows (format, clippy, tests, the exact tests printed). Workspace version
  `0.0.1`, `publish = false`, Rust 1.100.1 pinned.

Not ported, on purpose (`data.rs`): WPP's data sets and their interpolation, supplemental data,
`country.overwrites`, the constant-variance option, subnational data, the five-year model.

## 4. A. lifex, the standalone package

### 4.1 What a user installs

| Route | For whom | Recommendation |
|---|---|---|
| Release binaries: `lifex-<version>-<target>.tar.gz` (`.zip` on Windows) for `aarch64-apple-darwin`, `x86_64-apple-darwin`, `x86_64-unknown-linux-gnu`, `x86_64-pc-windows-msvc`, with a `SHA256SUMS` file | anyone, no Rust needed | **Yes, from 0.1.** A plain GitHub Actions matrix (four targets) rather than a release tool: few targets, fewer moving parts. Linux built on the oldest supported Ubuntu runner so the binary runs on older glibc. |
| `cargo install --git https://github.com/sinafala/lifex --tag v0.1.0 lifex-cli` | people with Rust | **Yes**, documented (needs access to the repository while it is private). |
| crates.io (`lifex`, `lifex-core`, `lifex-io`) | Rust developers who want the core as a library | **Later**, when the API settles (about 2 to 3 days: names, `publish`, docs.rs). Name availability not checked. |
| Homebrew tap, conda | | Not planned. |

Two Mac details. The binaries are unsigned (MDMx has no Apple Developer ID, as for its desktop
program), so a binary downloaded with a browser is quarantined by Gatekeeper; the guide shows
`xattr -d com.apple.quarantine lifex`, or downloading with `curl`, which sets no quarantine. And the
Linux binary should link the system's `libm` (glibc), not musl's: lifex takes `log`, `exp` and `pow`
from the system library, and the exact tests are checked against glibc's.

### 4.2 Commands

The public commands follow bayesLife's verbs, on a run folder:

```text
lifex run       --config run.toml                 # the whole run: fit (with a convergence rule),
                                                  # added populations, gap model, predictions,
                                                  # optionally MortCast's schedules
lifex fit       --config run.toml                 # run.e0.mcmc (+ the convergence rule, if set)
lifex continue  --run DIR --iter N                # continue.e0.mcmc
lifex extra     --run DIR --e0 FILE [--codes ...] # run.e0.mcmc.extra
lifex predict   --run DIR [--end-year Y] [--burnin B] [--nr-traj N] [--seed S] [--no-male]
                                                  # e0.predict, and e0.jmale.predict
lifex gap       estimate|predict --run DIR        # e0.jmale.estimate, e0.jmale.predict
lifex diagnose  --run DIR [--thin T] [--burnin B] # R-hat, effective sizes, e0.diagnose
lifex mortcast  --rates FILE --e0 FILE --out DIR  # MortCast's mortcast(), as now
lifex check     --e0 FILE [--start Y] [--present Y]   # what bayesLife's preparation would do
                                                  # with the file: countries, gains, outliers
```

`run-job` and `forecast-from-r` stay, under the same names, for MDMx and the parity work, and are
listed under "MDMx and development commands" in `--help` with `replay`, `check-prepared` and
`geweke`. Renaming them would break MDMx's scripts and `bench/` for no gain.

The convergence rule is an option of `fit` and `run`: `none` (bayesLife's default: run `iter`
iterations), `bayeslife-auto` (bayesLife's `iter = "auto"`: Raftery-Lewis through `e0.diagnose`,
already ported exactly), or `mdmx` (MDMx's loop, as `run-job` does it now).

A run's settings live in one TOML file (a sketch; the names follow bayesLife's arguments):

```toml
[data]
female = "e0F.txt"            # bayesLife's my.e0.file layout, or a long CSV (format = "long")
male = "e0M.txt"              # needed for the gap model
start_year = 1950
present_year = 2020

[mcmc]
nr_chains = 3
iter = 160000
thin = 10
seed = 1
threads = 4                   # results do not depend on it
convergence = "none"          # or "bayeslife-auto", "mdmx"

[predict]
end_year = 2100
burnin = 10000
nr_traj = 2000                # bayesLife's default: min(stored draws, 2000)
jmale = true

[fixes]                       # every fix off by default (section 4.5)
```

**Recommendation:** these commands and the TOML file. **Cost:** 1.5 to 2 weeks (the verbs exist as
library functions; most of the work is the run folder, the configuration and the error messages).

### 4.3 Inputs: how a user who is not MDMx supplies e0 data

| Format | For | Recommendation |
|---|---|---|
| bayesLife's `my.e0.file` layout: one row per country, columns `country_code`, `name`, `include_code` (2 estimation, 1 prediction only, 0 left out), optional `last.observed`, one column per year; tab-separated, or comma-separated for `.csv` | R users, and anyone who wants to check lifex against R bayesLife on the same file (`run.e0.mcmc(annual = TRUE, my.e0.file = ..., use.wpp.data = FALSE)`) | **The primary format.** Already read, and its preparation is bit-identical to bayesLife's on `wpp2019` and on all 68 of MDMx's stored runs. |
| A long CSV: `country_code,name,include_code,year,e0`, one row per country and year | people with data in a database or a data frame | **Yes**, converted to the table above on reading (a few days, included in 4.2's cost). |
| WPP's own CSV downloads | | **No, not in 0.1.** WPP's column names change between revisions. The guide gives a short R and Python snippet that writes a WPP download in the long format. |
| WPP data bundled in lifex | | **No.** lifex is not a data package. |

lifex requires `include_code`: without it bayesLife looks countries up in WPP's include tables,
which lifex does not ship (`data.rs` refuses other codes). `lifex check` says so plainly. Annual data
only, as for the model.

The CLI covers bayesLife's annual model on a user's own file, with the options of phase 1.1
(priors, bounds, per-country bounds, `dl.p1` and `dl.p2` in the TOML file). What bayesLife does with
R data packages (WPP's data sets and their interpolation, supplemental data, the include tables,
subnational data) stays in R, and reaches lifex through lifexR (section 5).

### 4.4 Outputs

A run folder:

```text
run/
  manifest.json      # lifex's version and commit, rustc, the system, every setting and fix,
                     # the seeds, the inputs' SHA-256, the time of each step
  prepared.csv       # the data as bayesLife's preparation leaves them (gains, levels, spread)
  chains/1/world.csv, chains/1/countries.csv, ...   # the stored draws, bayesLife's parameter names
  diagnostics.csv    # R-hat, effective sizes, Raftery-Lewis
  predictions/female/quantiles.csv   # country_code, year, quantile, e0 (bayesLife's 17 quantiles,
  predictions/male/quantiles.csv     #   by R's type-7 rule, as e0pred.options() sets them)
  predictions/*/trajectories.csv.gz  # optional (--trajectories)
  gap.csv            # the gap model's estimates
```

CSV throughout, because every tool reads it and it needs no new dependency. Parquet (smaller, typed)
later, behind a feature, if someone asks (2 to 3 days). The CLI does not write bayesLife's `.rda`
files: lifexR does that, through R (section 5). `run-job` keeps writing MDMx's files exactly as now.

### 4.5 Faithful by default, fixes by name

The default reproduces the packages as published, so that the default stays the reference for
parity with R. Each fix lifex has is a named option, documented with the issue it answers:

| Option | What it changes | Issue | MDMx |
|---|---|---|---|
| `lower_bound` (value, tries) | redraws trajectories below a bound, then clamps | bayesLife #9 | BL-16 |
| `stop_negative_e0` (added 5 December 2026) | stops where bayesLife leaves a trajectory's last year NaN (below e0 0 the year before) | bayesLife #9 | |
| `gap_ref_year` | the gap model's covariate year when the data begin after 1953 | bayesLife #10 | BL-5, BL-19 |
| `gap_min_e0d75` | leaves out (e0F - 75)+ when too few population-years have it | bayesLife #11 | BL-6 |
| `gap_eq2_sigma_fallback` | equation 2's sigma when it cannot be estimated | bayesLife #11 | yes (0.3429213, bayesLife's annual value) |
| `impute_male_beyond_projection` (added 5 December 2026) | fills every male year before the present year where bayesLife's weights run out and it stops | not reported | |
| `extra_from_all_chains` | added populations take world parameters from every chain | bayesLife #12 | |
| `raftery_skip_constant` | Raftery-Lewis skips parameters constant in a chain, reports short chains | bayesTFR #15 | |
| `mortcast_ax` (`mean`, `last`) | a_x from every year (MortCast's default) or the last | MortCast #6 | `last` |
| `mortcast_unreachable` (`ceiling`, `report`, `error`) | a target e0 the schedule cannot reach | MortCast #7 | BL-22 |

On the command line `--fix NAME[=VALUE]`, in the TOML file a `[fixes]` table; `--profile mdmx` sets
MDMx's set and its gap-patch rule. Every fix in force is written to `manifest.json`. A different
sampler (the slice step for k and λ_k planned for bayesLife #8) is a separately named sampler, never
the default. The same names are used by lifexR (`lifexR.options(fixes = ...)`).

### 4.6 Documentation, versioning, changelog

* **Documentation:** a new `README.md` (what lifex is and is not, install, a five-minute run on
  `wpp2019`); `docs/guide.md` (inputs, commands, the run folder, the fixes, the convergence rules);
  `docs/formats.md` (every input and output file, column by column); `docs/fidelity.md` (what is
  exact against R, on which systems, how it is checked; the fix table above, from
  `docs/upstream-issues.md`); `--help` for every command; `cargo doc` for the library. Each Rust
  function already names the R function it mirrors. **Cost:** about a week.
* **Versioning:** semantic versions, `0.x` until the parity report is accepted, Hana has seen it and
  the repository is public; then `1.0`. Before 1.0 a change to the command line, the TOML keys or an
  output file raises the minor version. `lifex --version` prints the version, the commit and the
  upstream versions mirrored ("bayesLife 5.3-1, bayesTFR 7.4-5, MortCast 2.8-0").
* **Changelog:** `CHANGELOG.md` in the Keep a Changelog style; each release says what changed, its
  parity status and the systems tested. Tags `vX.Y.Z`. lifexR keeps its own `NEWS.md` (R's
  convention) and tags `lifexR-vX.Y.Z`.
* **Release workflow:** about 3 to 4 days, with the binaries of 4.1.

### 4.7 How MDMx calls it

Across a process boundary only, as MDMx calls `Rscript` now:

* a small bridge in MDMx (beside `mdmx.rbridge`) runs the `lifex` binary as a subprocess on the work
  folder that `mdmx.bayeslife.write_run_inputs` already writes (`female.tsv`, `male.tsv`,
  `settings.json`), with `lifex run-job`, and reads MDMx's files back (`forecasts.csv`,
  `diagnostics.csv`, `gap.csv`, ...); MortCast's calls go to `lifex mortcast` the same way;
* a configuration switch (`[bayeslife] engine = "lifex"`, the binary's path and the pinned version);
* the stage's cache key holds `lifex --version`, the binary's SHA-256 and the run's settings, in
  place of R's package versions; `manifest.json` is kept with the run;
* MDMx never links `lifex-core`, never imports a Python extension of it, never loads lifexR, and
  never copies lifex's code into its repository. MDMx's public companion, when it uses lifex's runs,
  points to a public lifex release.

**Cost:** about a week, in MDMx, any time after lifex 0.1 (phase 2).

## 5. B. lifexR, the R package

### 5.1 The architecture: bayesLife's R code around lifex's loops

```text
user's script (unchanged, plus annual = TRUE)
  library(lifexR)            attaches bayesLife (and bayesTFR), then masks seven functions
    run.e0.mcmc(...)    ->   bayesLife's own R code: the WPP data packages or my.e0.file, the
                             supplemental data, meta, options, starting values, trace files, .rda
        each chain      ->   through bayesLife's hook mcmc.options$estimation.function:
                             lifex in the R process sweeps a chunk of buffer.size x thin iterations,
                             returns the draws; bayesLife's store.e0.mcmc writes them; repeat
    e0.predict(...)     ->   bayesLife's setup and output code (copied from bayesLife where there is
                             no hook); for each country one call to lifex for all its trajectories;
                             quantiles, traj_country<code>.rda and prediction.rda by bayesLife's code
    e0.jmale.*(...)     ->   the same: lifex estimates the gap model and draws the male trajectories
```

Why this design:

1. **Same inputs and outputs by construction** (Sam's decision): bayesLife's code reads and writes
   them. Nothing has to reproduce bayesLife's `.rda` objects, the trace-file format, compression,
   the summary files or the folder layout.
2. **Most of bayesLife's options come free**: everything the R code handles before the sampler is
   bayesLife's own handling (section 5.4).
3. **Little to port**: lifex needs entry points that take bayesLife's prepared data (`DLdata`:
   levels, gains and spread per country, supplemental rows included), the per-country bounds
   (`meta$country.bounds`), the options from `meta$mcmc.options` and the current state, and return
   draws. `Model::from_data` already takes prepared data; `Options` has to be filled from the
   meta instead of `Options::annual()`.
4. **The speed comes from where the time goes**: the scoping study measured the MCMC at 63 to 68 %
   of MDMx's runs and the projections (with MDMx's convergence checks, which are projections too),
   mostly `loess.lookup()`, at 32 to 37 %. Both move to lifex.

What stays in R costs time. The largest item is storage: bayesLife's `store.e0.mcmc` inserts each
stored draw parameter by parameter and country by country. On `wpp2019` annual (180 countries,
thin 10, 160,000 iterations) I estimate R's storage at roughly 30 s a chain against lifex's sweep
at about 130 s on four threads, against R's own 2.7 hours a chain; so lifexR's MCMC would be about
50 to 60 times bayesLife's on four threads, below the CLI's 76 (an estimate, to be measured). If
that matters, lifex can later write the trace files itself (values read back identical; a few
days).

How the seven functions are built:

* **`run.e0.mcmc`, `continue.e0.mcmc`:** lifexR's versions call bayesLife's own, with lifexR's
  sampler as `estimation.function` and `parallel = FALSE` (lifexR runs chains in one process; the
  threads come from `nr.nodes`, section 5.7). The sampler is passed as a function, so lifexR need
  not be attached for bayesLife to find it. bayesLife saves the options in the run's meta, so when
  the call ends lifexR writes bayesLife's default (`"e0.mcmc.sampling"`) back into the saved meta,
  with `on.exit` so that an error or an interrupt restores it too; the run folder is then a plain
  bayesLife run folder that bayesLife alone can read and continue. A continuation does the reverse:
  lifexR puts its sampler into the saved meta for the length of the call (bayesLife's
  `continue.e0.mcmc` reads the meta from disk) and restores bayesLife's afterwards. bayesLife's
  `iter = "auto"` loop (its `e0.diagnose` and its own internal continuation) runs as in bayesLife,
  on lifex, because the saved meta names lifexR's sampler until the outer call ends. bayesLife's
  options list names `bayesLifeHIV` in its `admin` entry, which suggests these hooks exist for
  extensions of this kind; I have not read bayesLifeHIV.
* **`run.e0.mcmc.extra`, `e0.predict`, `e0.predict.extra`, `e0.jmale.estimate`,
  `e0.jmale.predict`:** there is no hook (`traj.fun` is an argument of an internal function that
  nothing sets), so lifexR holds copies of their R code (GPL-3, credited), unchanged except that
  the inner loop calls lifex. The helpers they call are bayesLife's own (`bayesLife:::`), roughly
  twenty of them (an estimate; counted in phase 3).

### 5.2 The API surface (B1)

bayesLife 5.3-1 exports 76 functions and registers 39 S3 methods (read from its `NAMESPACE`, and
counted in R from a private library). Each export falls in one class:

| Class | Functions | lifexR |
|---|---|---|
| **(i) Compute that lifex replaces** (7) | `run.e0.mcmc`, `continue.e0.mcmc`, `run.e0.mcmc.extra`, `e0.predict`, `e0.predict.extra`, `e0.jmale.estimate`, `e0.jmale.predict` | masked by lifexR's versions, same names, arguments and defaults |
| **(i-b) Compute that stays bayesLife's** (16): it reads a run's outputs and costs little or is not where the time goes | `e0.diagnose`, `e0.raftery.diag`, `create.thinned.e0.mcmc`, `compute.loess`, `compute.residuals`, `e0.dl.coverage`, `e0.get.dlcurves`, `e0.world.dlcurves`, `e0.country.dlcurves`, `e0.predict.subnat`, `e0.jmale.predict.subnat`, `e0.median.shift`, `e0.median.set`, `e0.median.reset`, `e0.median.adjust.jmale`, `e0.shift.prediction.to.wpp` | bayesLife's own; they work on lifexR's runs because the files are bayesLife's. Candidates for later speed-ups (Raftery-Lewis is ported exactly) only if a profile shows the need. |
| **(ii) Readers, plots, maps, tables, converters, stores** (45) | `get.e0.mcmc`, `has.e0.mcmc`, `e0.mcmc`, `e0.mcmc.list`, `get.thinned.e0.mcmc`, `get.e0.prediction`, `has.e0.prediction`, `available.e0.predictions`, `get.e0.jmale.prediction`, `has.e0.jmale.prediction`, `get.rege0.prediction`, `get.e0.convergence`, `get.e0.convergence.all`, `get.e0.parameter.traces`, `get.e0.parameter.traces.cs`, `get.e0.trajectories`, `e0.coda.list.mcmc`, `e0.parameter.names`, `e0.parameter.names.cs`, `e0.parameter.names.extended`, `e0.parameter.names.cs.extended`, `e0.DLcurve.plot`, `e0.DLcurve.plot.all`, `e0.parDL.plot`, `e0.trajectories.plot`, `e0.trajectories.plot.all`, `e0.trajectories.table`, `e0.partraces.plot`, `e0.partraces.cs.plot`, `e0.pardensity.plot`, `e0.pardensity.cs.plot`, `e0.gap.plot`, `e0.gap.plot.all`, `e0.joint.plot`, `e0.joint.plot.all`, `e0.map`, `e0.map.all`, `e0.ggmap`, `e0.map.gvis`, `get.e0.map.parameters`, `get.e0.shift`, `convert.e0.trajectories`, `write.e0.projection.summary`, `store.bayesLife.convergence`, `store.bayesLife.prediction` | bayesLife's own, unchanged |
| **(iii) Options and constants** (8) | `e0options`, `e0mcmc.options`, `e0pred.options`, `e0mcmc.dlpriors.options`, `get.DLpriors`, `using.bayesLife`, `e0.DLisDecrement` (returns `FALSE`), `subnat.gap.estimates` (returns fixed estimates) | bayesLife's own; lifex reads the options from the run's meta, so changes made with them take effect in lifexR |

The S3 methods (`summary`, `print`, `get.mcmc.list`, `get.countries.table` and others on
bayesLife's classes) and bayesTFR's generic functions stay bayesLife's and bayesTFR's. So do
packages that read bayesLife's outputs, such as bayesPop's use of bayesLife's prediction folders
(from memory).

### 5.3 What "exactly like bayesLife" requires

* **(i), the seven:**
  * the same names, arguments and defaults (a test compares lifexR's `formals()` with bayesLife's);
  * the same argument checks, errors and warnings (bayesLife's code makes them);
  * the same files, folders and objects, written by bayesLife's code (trace files with their
    compression, `bayesLife.mcmc.meta.rda`, `bayesLife.mcmc.rda`, `traj_country<code>.rda`,
    `prediction.rda`, `joint_male/`, the thinned MCMCs, the ASCII trajectories and summary files);
  * the same returned objects, visible or invisible as in bayesLife;
  * the same use of `e0mcmc.options()` and `e0pred.options()`.

  Allowed differences: the speed; progress lines printed at chunk boundaries rather than every
  `verbose.iter` iterations; the random numbers (unless `rng = "R"`, section 5.5); the annual-only
  error; and one extra file, `lifexR.json` in the output folder (lifexR's and lifex's versions,
  the engine, random-number mode, threads, fixes and times), so that bayesLife's own `.rda` objects
  stay exactly bayesLife's.
* **(ii) and (i-b):** nothing beyond the files being bayesLife's, which the design guarantees.
  Tested by running them on lifexR's runs (section 6).
* **(iii):** nothing; lifex must honour whatever the meta holds (priors, bounds, slice widths,
  `dl.p1`, `dl.p2`, `sumTriangle.lim`, `nu`, per-country bounds from `country.overwrites`).

### 5.4 Model scope (B2)

**The five-year model is not supported** (Sam). lifexR's compute functions stop at once:

* `run.e0.mcmc(annual = FALSE)`, which is bayesLife's default:
  `lifexR implements bayesLife's annual model only. annual = FALSE (bayesLife's default, the
  five-year model) is not supported. Add annual = TRUE, or call bayesLife::run.e0.mcmc() for the
  five-year model.`
* the other six on a five-year simulation (`meta$annual.simulation` false or missing, as in
  bayesLife's bundled example run): the same message, naming the `bayesLife::` function to call.

lifexR keeps bayesLife's default `annual = FALSE` rather than changing it to `TRUE`: a script
written for the five-year model must stop, not quietly become an annual run. Readers and plots of
five-year runs are bayesLife's and keep working.

For Hana's information, not a plan: in bayesLife 5.3-1 the sampler has no annual-specific code
(`mcmc_estimate.R` never mentions `annual`), the trajectory function is the same for both, and
`year.step` only labels the projection years; the five-year data handling is R code that lifexR
leaves to bayesLife. So in this design the five-year model would be mostly testing: an estimate of
1 to 2 weeks if she wants it.

**Everything else in bayesLife's annual model**, and how lifexR covers it:

| Option | Where bayesLife handles it | In lifexR |
|---|---|---|
| `wpp.year` 2019 (the bundled `wpp2019`, interpolated to single years) | R (bayesTFR) | supported as is |
| `wpp.year` 2022, 2024 (with supplemental data before 1950) | R; needs the `wpp2022` or `wpp2024` package installed | supported once lifex accepts supplemental rows in the prepared data (small; phase 1) |
| `my.e0.file`, `my.locations.file`, `use.wpp.data`, `start.year`, `present.year`, `sex = "Male"` | R | supported as is |
| `mcmc.options` (priors, `e0mcmc.dlpriors.options`, bounds, slice widths, `dl.p1`, `dl.p2`, `sumTriangle.lim`, `outliers`, `buffer.size`, `country.overwrites`, `include.hiv.countries`) | R builds the meta | supported once lifex reads its options and per-country bounds from the meta (phase 1, shared with the CLI) |
| `constant.variance` | R sets the spread to 1 in the data; the trajectories need it too | supported after a small port in the projection |
| `iter = "auto"` (Raftery-Lewis loop) | R, with `e0.diagnose` | supported as is |
| `compression.type` | R storage | supported as is |
| `parallel`, `nr.nodes`, `...` for snowFT | R workers | threads in one process (5.7); snowFT's own arguments accepted and ignored, with a note |
| `seed` | `set.seed` in R | section 5.5 |
| `e0.predict`'s arguments (`end.year`, `nr.traj`, `thin`, `burnin`, `use.diagnostics`, `save.as.ascii`, `start.year`, `output.dir`, `subdir`, `low.memory`, `ignore.last.observed`, `seed`, `predict.jmale`) | R setup and output code | supported (the copied code keeps them) |
| `e0.jmale.estimate` with bayesLife's defaults | R and hett | lifex (bit-identical estimates on Apple Silicon) |
| `e0.jmale.estimate` with `estDof.eq1` or `estDof.eq2 = FALSE`, other `start` values, `constant.gap.eq2 = FALSE` | R and hett | not ported: bayesLife's own code for that step, with a one-line message (settled) |
| `e0.jmale.predict` with `resample.outrange = FALSE` | R | not ported: the same rule |
| `e0.median.adjust.jmale` (its adjustment factors) | R, through bayesLife's internal male projection | bayesLife's own function (class i-b), so bayesLife's code, unchanged |
| `run.e0.mcmc.extra`'s arguments (`countries`, `my.e0.file`, `iter`, `thin`, `burnin`, `country.overwrites`) | R | supported (the copied code keeps them; lifex's `extra` does the sampling) |
| subnational (`e0.predict.subnat`, `e0.jmale.predict.subnat`) | R, reading national predictions | bayesLife's own, on lifexR's national runs |

MDMx's fixes are available in R through `lifexR.options(fixes = ...)`, with the names of
section 4.5, all off by default.

### 5.5 Same seed, same results (B3)

**Sequential runs.** lifex already has every piece of an exact replay of bayesLife's sequential
runs on Apple Silicon: R's Mersenne-Twister with `set.seed`'s scrambling, inversion normals,
`exp_rand`, `rgamma`, `rt` and `sample()` (12,338 draws bit-identical); one chain of 160,000
iterations of an HMD run equal to R's chain to R's 15 printed digits; `e0.predict(seed = 9)` and the
male prediction bit-identical; `run.e0.mcmc.extra` within 5e-15. In lifexR's design the replay is
simpler still, because R itself draws the starting values and does every `sample()` outside the
loops: each call into lifex takes `.Random.seed` (626 integers) and gives it back advanced. What
lifexR adds: the state in and out, a check that `RNGkind()` is R's default (Mersenne-Twister,
Inversion, Rejection; otherwise an error saying so), the exact kernel, one thread, fixes off.
**Cost: 2 to 3 days**, plus 2 to 3 days for the test that compares a lifexR run folder with
bayesLife's for the same seed (section 6), which is also the strongest acceptance test lifexR can
have. This is little extra work, so it is in the plan, as an option.

Its price is speed: the exact kernel on one thread made the MCMC 5 to 6.5 times R's (phase 1),
against 22 to 32 times on one thread and 57 to 83 times on four with the fast kernel and lifex's
streams. The trajectories are much faster in either mode. And it is shown only on Apple Silicon. On
Intel Macs, Linux and Windows, R's arithmetic differs: lifex fuses multiply-adds exactly where R's
arm64 build does, and I believe x86_64 builds of R fuse none; and R's `sum()` accumulates in
`long double` (from memory), which is 80 bits on x86_64 and the same as `double` on Apple Silicon
(verified on this Mac: `.Machine$sizeof.longdouble` is 8). The replay test will say whether it
holds elsewhere; lifexR does not promise it there.

**Parallel runs.** bayesLife's `parallel = TRUE` runs each chain in a snowFT worker on an rlecuyer
stream (L'Ecuyer's MRG32k3a), seeded by `.lec.SetPackageSeed(seed:(seed + 5))` and selected with
`RNGkind("user")` (read in snowFT 1.6-1 and rlecuyer). Reproducing that needs lifexR to let
bayesLife start its workers, load lifexR in each, port MRG32k3a with rlecuyer's per-stream flags,
and read and write the worker's current stream through rlecuyer's unexported entry points; then
test it across processes, where snowFT's own issues (bayesLife #13, bayesTFR #17, snowFT #1 and #2)
apply. **About 1 to 1.5 weeks, and fragile.** Left out, under Sam's rule: `parallel = TRUE` with
`rng = "R"` stops with a message.

**The default** is lifex's own streams (`rng = "lifex"`), because Sam is not worried about
replication and speed is the point: a run is reproducible for a given seed and lifexR version, and
does not depend on the number of threads. lifexR derives lifex's 64-bit seed from R's generator at
the start of each chain and each prediction, so `set.seed()` before a call, or the `seed` argument,
makes the run repeatable. Results differ from bayesLife's as one R run differs from another with another seed
(the parity report, section 6).

### 5.6 The build (B4)

| | (a) R package with the Rust compiled in (extendr, rextendr) | (b) R package that calls the `lifex` binary | (c) other routes |
|---|---|---|---|
| How R talks to lifex | in process, on R's vectors; R can interrupt between chunks | files in and out, a process per call | (c1) a C-ABI library with hand-written `.Call` glue; (c2) the savvy framework instead of extendr (from memory) |
| Fit to section 5.1 | good: many small calls (a chunk of a chain, one country's trajectories) with R objects in and out | poor: every chunk and country through files; the meta must be serialised for Rust | (c1) as (a) with more glue; (c2) as (a) |
| Easiest on a Mac (Sam's criterion) | yes: `R CMD INSTALL` with Rust installed; `R CMD INSTALL --build` makes a binary package that installs without Rust | the R side is plain R, but the binary must be installed separately and found | (c1) no; (c2) about the same as (a) |
| Installation without Rust | the binary package (`.tgz`), tied to R's minor version (4.5) and the architecture | yes, with the separately installed binary | |
| CRAN (later) | possible under CRAN's Rust rules: vendored crates, an offline build, at most two build jobs, the Rust version reported, a minimum Rust version CRAN's builders have (lifex pins 1.100; it would have to support older); from memory | CRAN does not let a package download executables (from memory), so the binary could not come with it | |
| Windows (later) | the `x86_64-pc-windows-gnu` target with Rtools; I have not checked the current Rtools' Rust support | the Windows binary | |
| Licence | GPL-3 package containing GPL-3 code: fine | fine | fine |

**Recommendation: (a), extendr**, built on the Mac. lifexR lives in the lifex repository
(`r/lifexR/`, settled) and depends on `lifex-core` by path; a script vendors the crates into
the package before `R CMD build`, so the source package is self-contained. One Mac detail, verified
here: `Rscript` does not see `~/.cargo/bin` (`Sys.which("cargo")` is empty), and Positron runs
without the login `PATH`, so the package's `Makevars` must add `$(HOME)/.cargo/bin` to `PATH` (the
extendr template does this, from memory).

**How Hana installs it:** the binary package built for her Mac and R version,
`install.packages("lifexR_0.1.0.tgz", repos = NULL, type = "binary")`, after
`install.packages("bayesLife")`; or from source with Rust installed by `rustup` (about five
minutes). Which Mac she uses (Apple Silicon or Intel) and which R version need to be found out: an
Intel binary has to be built on an Intel runner (GitHub's macOS 13 image) or by cross-compiling.

**Later work** (not now): CRAN (vendoring checks, the Rust-version policy, the CRAN review), Linux
and Windows binaries, R-universe (which builds binaries for all three from a public repository,
from memory), lifexR CI on three systems. About 2 to 3 weeks in all.

### 5.7 Being a swap-in (B5)

* **Relation to bayesLife:** `Depends: bayesLife (>= 5.3-1)`. `library(lifexR)` attaches bayesTFR
  and bayesLife first and lifexR on top, so lifexR's seven functions mask bayesLife's (R prints the
  usual "masked from package:bayesLife" message) and everything else is bayesLife's. lifexR imports
  nothing it does not use and re-exports nothing.
* **How a user switches:** replace `library(bayesLife)` with `library(lifexR)` (or add it after);
  add `annual = TRUE` if the script did not have it. The function names, arguments and defaults are
  bayesLife's. Calls written `bayesLife::run.e0.mcmc(...)` bypass lifexR, and the documentation
  says so. To compare the two in one session, `lifexR.options(engine = "bayesLife")` makes the seven
  functions call bayesLife's own.
* **lifexR's options**, kept out of the functions' arguments so that the signatures stay
  bayesLife's:

  ```r
  lifexR.options(
    engine = "lifex",   # or "bayesLife": the seven functions call bayesLife's own
    rng = "lifex",      # or "R": bayesLife's random numbers, sequential runs only (5.5)
    threads = NULL,     # NULL: 1 with parallel = FALSE, nr.nodes with parallel = TRUE
    kernel = "fast",    # "exact" is used whenever rng = "R"
    fixes = list()      # the named fixes of section 4.5, all off by default
  )
  ```

  `parallel` and `nr.nodes` keep bayesLife's meaning of "use more cores": lifexR runs the chains in
  one process and updates the countries of an iteration on `nr.nodes` threads, which does not change
  the draws. No snowFT cluster is started, which also avoids bayesLife #13 and snowFT #1.
* **The bayesLife version:** lifexR copies some of bayesLife's code and calls its internals, so it
  is tied to the versions it was tested with (5.3-1). At load it checks `packageVersion("bayesLife")`;
  on another version its compute functions stop with a message naming the tested versions, unless
  the user sets `lifexR.options(allow.untested = TRUE)`.
* **bayesLife's examples and tests as acceptance tests:** section 6.

### 5.8 MortCast (B6)

**Not in lifexR, at any priority for now.** MortCast's work is already compiled C in R: lifex is
faster on MDMx's runs only because R starts once per run (28.4 s against 10.5 s for 48 runs, the
parity report, section 7), which an R user does not pay. lifex's `mortcast` command stays for MDMx
and for people without R. Revisit if Hana asks, or if an R user wants MortCast #7's report of
unreachable targets, which belongs upstream in MortCast anyway.

### 5.9 Names (B7)

Settled: **lifex** (the Rust package and program) and **lifexR** (the R package). Neither contains
bayesLife's name. Both say, in the README, the DESCRIPTION and the start-up message: "lifexR is not
bayesLife. It is not part of bayesLife and is not endorsed by its authors. It uses bayesLife's own
R code for its inputs and outputs and lifex, an independent port to Rust, for the computing. Please
report problems with lifexR to lifex, not to bayesLife's authors." The copied R code is credited to
bayesLife's authors (how is a question for Hana, section 8).

## 6. C. Acceptance and testing

| Criterion | How | Where |
|---|---|---|
| bayesLife's documented examples run through lifexR | The examples are extracted from bayesLife's installed help (`tools::Rd2ex`). Every example that runs the MCMC is in `\dontrun` and uses the default five-year model (verified), so each is run as written (it must stop with the annual-only message) and with `annual = TRUE` added (it must run). The examples that read bayesLife's bundled run (`ex-data`, a five-year run of 180 countries on `wpp2019`) are run with lifexR attached and must behave as under bayesLife. The adapted copies are kept in lifexR's tests, each with its source and the one change. | CI (macOS) |
| bayesLife's own tests | Its annual test `test.run.annual.simulation` (an annual run, added countries, projections, the male projection, tables) with `wpp2019`, through lifexR; with `wpp2024` locally when that package is installed. Its other run tests (`test.estimate.mcmc`, `test.imputation`, `test.my.locations.extra`, `test.reproduce.simulation`, `test.run.mcmc.simulation.auto`, `test.estimate.mcmc.with.overwrites`) in annual versions, with the change recorded. | CI (short runs); locally (long) |
| The readers, plots, maps and tables work on lifexR's runs | Every function of classes (ii) and (i-b) called on a short lifexR run (plots to files); each must return without error and produce its file. | CI |
| The same results for the same seed (`rng = "R"`, sequential) | lifexR and bayesLife run with the same seed on `wpp2019` annual (two chains of a few hundred iterations, `e0.predict` with the male projection, `run.e0.mcmc.extra`): every trace value read back by `get.e0.mcmc`, every quantile and trajectory `identical()`; the `.rda` objects equal apart from paths. | CI on Apple Silicon |
| Otherwise within R's own seed-to-seed spread (`rng = "lifex"`) | As in the parity report's section 6, on public data: three lifexR runs and three bayesLife runs (another seed each) of `wpp2019` annual, forecasts compared with bayesLife's run-to-run differences. The R runs take hours, so this is a local check (the M4), its results kept in `docs/` (derived from `wpp2019`, which is allowed). | locally |
| Speed | A script (`bench/lifexR_speed.R`) times bayesLife and lifexR in both modes on `wpp2019` annual, step by step; it produces the performance report's table. | locally |
| CI | lifex crates on macOS, Linux and Windows (as now). lifexR on macOS (Apple Silicon), with R 4.5.3, bayesLife 5.3-1 and `wpp2019`: `R CMD check` (no errors or warnings; any note explained) and the tests above. Linux as a non-blocking job, Windows later (5.6). | GitHub Actions |
| Data | Only bayesLife's bundled `wpp2019` and synthetic data in the repository and in CI; never HMD, WPP raw files or UNAIDS data, nor values derived from them. | all |

## 7. D. Phases and estimate

Prerequisite: the parity checks finish and Sam accepts the parity report (the scoping plan's stop
rule). Building starts only after that verdict, when the coordinator says so (Sam, 5 December).
Not counted below.

| Phase | Content | Estimate | Gate |
|---|---|---|---|
| **1. lifex 0.1, standalone** | 1.1 lifex's options and per-country bounds from settings (not only `Options::annual()`), supplemental rows in the prepared data, constant variance in the trajectories: shared with lifexR (2 to 3 days). **Done 5 December 2026** (branch `phase-1.1`, about a day; below). 1.2 The commands and TOML file of 4.2, the long CSV of 4.3, the run folder and manifest of 4.4, the fixes and profile of 4.5, `lifex check` (1.5 to 2 weeks). 1.3 Documentation and changelog (about a week). 1.4 The release workflow and binaries, v0.1.0 (3 to 4 days). **1.2 to 1.4 built 5 December 2026** (branch `phase-1-cli`; below): the gate's independent check is briefed (`docs/brief-independent-check.md`), no tag or release made. **Merged into `main` 5 December 2026** (`98e793b`), with the fidelity change for trajectories below e0 0 (`0b9db77`, below); the gate's independent check is next, then the tag. | **3.5 to 4 weeks** | CI green on three systems; an independent agent does a `wpp2019` annual run from the guide alone |
| **2. MDMx on lifex** (in MDMx; any time after phase 1) | The bridge, the switch, the cache keys (4.7); the six US runs through MDMx's pipeline with lifex as an integration check, outside the record; lifex for new runs only, row D2 and the articles' text revised when the first lifex run enters a record (section 2). | **about 1 week** | MDMx's tests pass; the US check matches the parity report |
| **3. lifexR 0.1, on the Mac** (can start after 1.1) | 3.1 The extendr package, the vendoring script, the `Makevars`, a binary build (3 to 4 days). 3.2 lifex's entry points for R: a chunk of a chain from bayesLife's meta and state, one country's trajectories, the gap estimates, one country's male trajectories, the added countries (about a week). 3.3 The R side: the hook for `run.e0.mcmc` and `continue.e0.mcmc`, the copies of the other five, the annual-only errors, `lifexR.options`, the version check, the rule for unported options, `lifexR.json` (1 to 1.5 weeks). 3.4 The sequential replay, `rng = "R"` (2 to 3 days). 3.5 The acceptance tests of section 6 and CI on macOS (1 to 1.5 weeks). 3.6 README, a vignette ("lifexR in place of bayesLife"), help pages for the seven functions (3 to 4 days). **3.1 to 3.6 done 5 December 2026** (branch `phase-3-lifexr`, about a day; `docs/phase-3.md`). **Merged into `main` 5 December 2026** (`063d3bf`). | **4.5 to 6 weeks** | Section 6's criteria |
| **4. For Hana** | The performance report on public data (bayesLife against lifexR in both modes, and the CLI, on `wpp2019` annual; MDMx's runs only as the parity report's test statistics), with the script that makes it; the binary and source packages; a one-page note on what lifex and lifexR are and are not; a read by a fresh agent as a bayesLife user would read it, and its fixes. Sam reviews, then sends. **Done 6 December 2026 and released as v0.1.1** (`docs/performance.md`, `docs/overview.md`, lifexR's packages for R 4.5 and 4.6 on the release; `docs/RESUME.md`); Sam's review next. | **0.5 to 1 week** | Sam's OK |

**Phase 1.1, delivered (5 December 2026, branch `phase-1.1`).** In `lifex-core`, faithful by
default (every earlier test passes unchanged):

* **Options from settings.** `Options::set(name, values)` and `Options::apply` take bayesLife's
  names, nested names joined by dots (`"Triangle.c.prior.low"`), and replace one value as
  `mcmc.options` does; `Options::get` reads one, `Options::NAMES` lists the 59 settings lifex takes
  (bayesLife's others, `buffer.size`, `auto.conf`, `include.hiv.countries` and the R functions, are
  not sampler settings). The world parameters' starting values (`ini`, one per chain or one for
  all) are honoured as `update.ini.values` and `.match.length.to.nr.chains` honour them
  (`mcmc::initial_state_for_chain`, `Options::ini_warnings`).
* **Per-country bounds.** `Options::country_overwrites` holds bayesLife's `country.overwrites`
  (`options::CountryOverwrite`, R's column names through `CountryBounds::r_name` and
  `parse_r_name`); `Options::bounds_for(code)` applies the rows in order, and
  `options::merge_overwrites` merges them as `run.e0.mcmc.extra` does;
  `lifex_io::read_country_overwrites` reads them in bayesLife's layout. The populations
  `run.e0.mcmc.extra` processes again get their starting values within the options' bounds, not
  their own, as in bayesLife (`extra::initial_extra`).
* **Data settings.** `data::prepare_data(table, &DataSettings, &opts)`: `start_year`,
  `present_year`, `constant_variance` (every spread 1) and `supplemental` (a table in the e0
  file's layout, prepared as bayesTFR's `.get.suppl.matrix.and.regions` and bayesLife's
  `.do.part.e0.mcmc.meta.ini` prepare WPP's: each country's supplemental gains after its others,
  counted in omega's shape; `Prepared::supplemental` records them). `prepare` and
  `prepare_with_extra` keep their signatures and bayesLife's defaults; supplemental data with
  added populations are refused (`DataError::SupplementalWithExtra`; lifexR leaves that case to
  bayesLife's own code).
* **The model from parts.** `mcmc::Model::from_parts(data, bounds, &opts)`: the model as
  lifexR will build it from bayesLife's meta (`get.DLdata.for.estimation`, `meta$country.bounds`,
  `meta$mcmc.options`).
* **Trajectories.** `projection::TrajectorySettings` (`dl.p1`, `dl.p2`, `constant_variance`,
  the lower bound) and `generate_trajectory`; `country_trajectories`, one country's trajectories
  from given draws, the call lifexR's copy of `e0.predict` makes per country. `project_female`
  reads the run's constant variance from the prepared data.

Tested against R 4.5.3 with bayesLife 5.3-1 in a private library, on synthetic data only
(`fixtures/make_fixtures_settings.R`; 25 new tests, 9 of them against R's fixtures): R's options
under lifex's names, before and after changing every setting but most starting values (each
starting value is checked against its parameter in a core test); the prepared data, bounds and
omega's shape with options and overwrites, with constant variance and with supplemental data, bit
for bit; R's sequential chains in each of those cases replayed draw by draw (200 iterations,
within R's 15 digits, both from lifex's preparation and from R's meta through
`Model::from_parts`); `e0.predict` with constant variance (9,300 trajectory values, all
bit-identical); and `run.e0.mcmc.extra` with overwrites in the fit and in the extra step (2,160
values within 5.1e-15).

For phases 1.2 and 3: the CLI's TOML maps a `[mcmc_options]` table, flattened with dots, onto
`Options::apply`, and an overwrites file onto `read_country_overwrites`; lifexR flattens
`meta$mcmc.options` the same way (`make_fixtures_settings.R`'s `flatten` is a working version) and
passes `DLdata` and `country.bounds` to `Model::from_parts`. Still to add in 3.2: a chunk of a chain
must store draws where bayesLife does, at multiples of `thin` and the chain's last iteration, not
at the end of each chunk (`ChainRunner::advance` stores at the end of each call). Found on the way:
`e0.jmale.estimate(include.suppl.gap = TRUE)` is another option lifex has not ported (the settled
fallback rule covers it); and lifex refuses include codes other than 0, 1 and 2, where bayesLife
leaves code 3 out (or includes it with `include.hiv.countries = TRUE`), an open choice for 1.2's
input checks. bayesLife's behaviours found are in `docs/upstream-issues.md`.

**Phase 1.2 to 1.4, built (5 December 2026, branch `phase-1-cli`).** Everything is in the lifex
program (`crates/cli`, now a library with a thin `main.rs`); **no core API changed**.

* **1.2.** The commands of 4.2 (`run`, `fit`, `continue`, `extra`, `predict`, `gap
  estimate|predict`, `diagnose`, `mortcast`, `check`) on the run folder of 4.4 (`manifest.json`
  with the build, every setting and fix, the seeds, the inputs' SHA-256 and each step; copies of
  the inputs; `populations.csv`, `prepared.csv`; each chain's `world.csv`, `countries.csv` and
  `state.json`, so that a continued chain goes on exactly as without a stop; `diagnostics.csv`,
  `convergence.json`; `gap.csv`; `predictions/<sex>/quantiles.csv`, `mean_sd.csv`, optionally
  `trajectories.csv.gz`). The TOML file of 4.2 with bayesLife's defaults (`[data]`, `[mcmc]` with
  `convergence = "none" | "bayeslife-auto" | "mdmx"` and `iter = "auto"`, `[mcmc.auto]`,
  `[mcmc.mdmx]`, `[mcmc_options]` flattened onto `Options::apply`, `[extra]`, `[predict]`, `[gap]`,
  `[diagnose]`, `[fixes]`, `profile`, `[output]`); unknown keys are errors. The long CSV of 4.3.
  The fixes of 4.5 by name (`--fix NAME[=VALUE]`, `[fixes]`), `--profile mdmx`; `lifex mortcast`
  is now faithful by default (MortCast's mean a_x; MDMx passes `--profile mdmx`). `lifex check`.
  `run-job` and `forecast-from-r` write the same files byte for byte as at `39ae650` (checked on a
  wpp2019 job with added populations, and on an R run of it), listed after `--help` with the other
  development commands.
* **The decisions on 1.1's questions, applied.** Include code 3 is left out, or joins the
  estimation with `include_hiv_countries = true` (in the CLI's input layer, by bayesLife's rule;
  `lifex check` lists such rows); supplemental data with `extra` are refused; unknown
  `country.overwrites` columns are refused, documented as a deliberate difference.
* **Tested against R** (R 4.5.3, bayesLife 5.3-1 in a private library, synthetic data only;
  `fixtures/make_fixtures_cli.R`): the run's populations with include code 3 both ways and the
  populations `run.e0.mcmc.extra` processes; `e0.predict`'s quantiles, means and standard
  deviations (3,534 values, bit-identical; the standard deviation needs R's fused multiply-add on
  Apple Silicon); `run.e0.mcmc.extra`'s posterior draws (48 cases). End-to-end tests: a continued
  chain equals one run, the threads change nothing, the extra step, the convergence rules, the
  wpp2019 predictions, `run-job`, the settings' errors.
* **Found:** `run.e0.mcmc.extra(iter = ...)` runs each chain's own total iterations, not `iter`
  (checked in R; `lifex extra` has no `iter`); its thinning starts at `thin` and stops when `thin`
  exceeds the draws (reproduced). Both in `docs/upstream-issues.md`, not reported.
* **1.3.** `README.md` rewritten; `docs/guide.md`, `docs/formats.md`, `docs/fidelity.md`,
  `CHANGELOG.md`; `--help` for every command and option; `examples/wpp2019/` (wpp2019 through
  bayesLife's own interpolation, 15 digits, with `make_example.R`).
* **1.4.** Version 0.1.0; `.github/workflows/release.yml`: four targets (macOS arm64 and Intel,
  Linux on Ubuntu 22.04, Windows with the C runtime linked in), each tested on its own system and
  running the example before it is packaged with the documents and the example; `SHA256SUMS`; a
  **draft** release only when a tag `vX.Y.Z` is pushed, after checking it against the version; a
  push to `release-check/<name>` rehearses everything but the draft (since 6 December 2026, a run
  started by hand, to save the private repository's minutes).

**The merge and the fidelity change (5 December 2026).** Phases 1 and 3 are merged into `main`
(`98e793b`, `063d3bf`). Then, under Sam's standing rule (faithful by default, fixes as named
options), a female trajectory that falls below e0 0 in the year before its last is NaN in its last
year, as in bayesLife (a warning, the summaries without it, the male projection stopping where
bayesLife's stops), with the old error as the fix `stop_negative_e0` (`0b9db77`;
`docs/fidelity.md`, section 2; tested against R with `fixtures/make_fixtures_negative.R`). The core
API grew `BoundCounts::nan`, `TrajectorySettings::stop_negative_e0`, `project_female_with`,
`quantile7_na_rm` and `GapError::FemaleNaN`; `project_female` keeps its signature. Authors, roles and
citation followed (`7c246b9`: `CITATION.cff`, `NOTICE`, the README sections).

**In all: about 9.5 to 12 weeks of agent-assisted work.** Phases 1 and 3 can run side by side in two
worktrees once 1.1 is done, and phase 2 beside either, so the calendar time is about 6 to 8 weeks.
Sam's time: about a day per phase (decisions and reviews), plus the meeting with Hana. The scoping
study's phase 3 ("bindings and release", 3 to 4 weeks) is larger here because the CLI becomes a
tool for others and lifexR covers the whole of bayesLife's annual API, not a thin binding.

**Later work, not in the estimate:**

| Item | Estimate |
|---|---|
| lifexR on CRAN or R-universe, with Linux and Windows binaries and CI on three systems | 2 to 3 weeks |
| lifex on crates.io | 2 to 3 days |
| Reproducing bayesLife's parallel runs (5.5) | 1 to 1.5 weeks |
| The five-year model in lifexR, if Hana wants it (5.4) | 1 to 2 weeks |
| lifex writing bayesLife's trace files itself, to speed up lifexR's storage (5.1) | a few days |
| Parquet output in the CLI | 2 to 3 days |
| Python bindings | not planned (not asked for; MDMx may not import them) |
| MortCast in lifexR | not planned (5.8) |

**Risks.**

* **bayesLife's next release.** lifexR copies bayesLife's code and calls roughly twenty of its
  internals with `:::`, which a new release may change. Mitigated by the version check (5.7) and a
  review of each release's changes; removed if Hana adds hooks (section 8).
* **R overhead.** What stays in R (storage, quantiles, reading traces) limits lifexR's speed-up below
  the CLI's. Measured in phase 3; the remedy (lifex writing the trace files) is known.
* **Platforms.** The replay is shown on Apple Silicon only; elsewhere lifexR offers lifex's streams.
* **Distribution while private.** Giving Hana a binary is distribution under GPL-3, which obliges
  offering the source; the source package contains it, so sending both satisfies it (from memory of
  GPL-3's section 6).
* **Maintenance.** As the scoping report said: agents will maintain most of the code, and few
  demographers read Rust. lifexR's R side is mostly bayesLife's own code, which helps.

## 8. What to raise with Hana (a list for later)

No decision is open: Sam settled the last four on 5 December 2026 (section 2). These are questions
for Hana's review, to keep until then:

1. Whether she would accept small hooks in bayesLife (a sampler given as a function, a hook for the
   trajectory loop, the gap model and the added countries), which would let lifexR drop its copies
   of bayesLife's code (section 5.1 and the risks in section 7).
2. How she wants bayesLife's authors credited for the code lifexR copies. My suggestion: as
   copyright holders, role `cph`, with a note that they are not involved in lifexR.
3. Whether she wants the five-year model in lifexR (section 5.4 has the estimate).
4. The R-level speed-up already reported (bayesLife #16: `findInterval()` in place of `cut()` in
   `loess.lookup`, the same results about a quarter faster), which helps bayesLife's own users
   whatever lifexR does.

## 9. Evidence: what was verified, and what is from memory

**Read in code or files:**

* lifex at `7d1d791`: `README.md`, `Cargo.toml`, the CI workflow, `docs/phase-1.md`,
  `docs/phase-2.md`, `docs/parity-report.md`, `docs/upstream-issues.md`, `docs/brief-mortcast.md`,
  `docs/RESUME.md`; the CLI's commands (`crates/cli/src/main.rs`, `job.rs`, `mortcast_cmd.rs`);
  `options.rs` (`Options::annual()` only), `data.rs` (what is not ported), `mcmc.rs`
  (`Model::from_data`, `ChainRunner::advance`, `run_chain_replay`), `rng.rs`, `rrng.rs`, `gap.rs`
  (`GapOptions`: no `estDof = FALSE`, no `constant.gap.eq2 = FALSE`, no `resample.outrange = FALSE`),
  `projection.rs` (no constant variance).
* bayesLife 5.3-1's source (the CRAN tarball in MDMx's `work/rust-scoping/src/`, SHA-256 checked
  against the scoping report): `NAMESPACE`, `DESCRIPTION`, `R/run_mcmc.R` (the `estimation.function`
  and `parallel.init.function` hooks, `set.seed`, the sequential and parallel paths, the extra
  countries), `R/e0options.R` (the defaults, including `estimation.function = "e0.mcmc.sampling"` and
  the `admin` entry naming bayesLifeHIV), `R/mcmc_estimate.R` (no `annual` anywhere; `DLdata` with
  supplemental rows), `R/mcmc_storage.R`, `R/projection_fcns.R` (`traj.fun`, `year.step`, the gap
  model and male projection), `R/wpp_data.R`, `src/functions.c`, `tests/run_tests.R`,
  `tests/test_functions.R` (the annual test with `wpp2019` and `wpp2024`), the examples in `man/`
  (every MCMC example in `\dontrun`, all on the five-year default).
* snowFT 1.6-1's `performParallel` and stream set-up; bayesTFR 7.4-5's `bDem.performParallel`.
* MDMx: `src/mdmx/bayeslife.py` (how the runs are called), the scoping report
  (`work/rust-scoping/report.md`), CLAUDE.md.

**Run on this Mac:**

* bayesLife 5.3-1 installed from the CRAN tarball into a private library in the session's scratch
  folder (the default library untouched), with R 4.5.3; its 76 exports listed with their arguments,
  and the classification of section 5.2 checked to cover all 76 exactly once; 39 registered S3
  methods; the bundled example run is five-year (`annual.simulation` unset) with 180 countries on
  `wpp2019`; `subnat.gap.estimates(annual = TRUE)` returns σ₂ = 0.3429213.
* rlecuyer's `.lec.CurrentStream`, `.lec.CreateStream`, `.lec.SetPackageSeed` and
  `.lec.CurrentStreamEnd` printed (read-only): `RNGkind("user")` and per-stream flags.
* R's default `RNGkind()` (Mersenne-Twister, Inversion, Rejection), `.Random.seed` of length 626
  starting 10403; `.Machine$sizeof.longdouble` is 8 on this Mac; `Sys.which("cargo")` is empty in
  `Rscript`; rustc 1.100.1 in `~/.cargo/bin`.

**From memory, to check when the work starts:** that x86_64 builds of R do not fuse multiply-adds
and that R's `sum()` accumulates in `long double`; CRAN's rules for Rust packages; extendr's
template adding `~/.cargo/bin` to `PATH`; savvy; R-universe's Rust support; Rtools' Rust support;
that `wpp2022` and `wpp2024` are installed from GitHub rather than CRAN (bayesLife's `Suggests` lists
only `wpp2010` to `wpp2017`, which fits); bayesPop's reading of bayesLife's prediction folders;
GPL-3's source obligation; that binary R packages are tied to R's minor version and architecture.
**Estimates, not measurements:** every cost in weeks, and lifexR's storage overhead in 5.1.
