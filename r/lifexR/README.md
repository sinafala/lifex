# lifexR

lifexR runs R scripts written for the **annual model of bayesLife 5.3-1** (Bayesian projection of
life expectancy) with the computing done by **lifex**, an independent port of the model to Rust.
Replace `library(bayesLife)` with `library(lifexR)`, add `annual = TRUE` to `run.e0.mcmc()` if
the script did not have it, and run the script as before.

**lifexR is not bayesLife.** It is not part of bayesLife and is not endorsed by its authors. It
uses bayesLife's own R code for its inputs and outputs and lifex, an independent port to Rust, for
the computing. Please report problems with lifexR to lifex
(<https://github.com/sinafala/lifex/issues>), not to bayesLife's authors, and say that the run was
made with lifexR (below, "Telling a lifexR run apart").

**Status: version 0.1.2, a private preview.** Built and tested on macOS (Apple Silicon) and Windows
(x86_64) with R 4.5.3 and R 4.6.2, bayesLife 5.3-1 and bayesTFR 7.4-5. The same-seed reproduction
of bayesLife (`rng = "R"`) is shown on Apple Silicon only. CRAN and Linux binaries are later work.

## How it works

`library(lifexR)` attaches bayesLife and masks seven of its functions with versions of the same
name, arguments and defaults: `run.e0.mcmc`, `continue.e0.mcmc`, `run.e0.mcmc.extra`,
`e0.predict`, `e0.predict.extra`, `e0.jmale.estimate` and `e0.jmale.predict`. Every other
function is bayesLife's own.

bayesLife's R code reads the data, builds the run's `meta`, draws the starting values, stores the
draws and writes every output file. lifexR keeps all of it and replaces only the loops where the
time goes:

* the MCMC sweep, through bayesLife's own hook `mcmc.options$estimation.function` (lifex runs a
  chunk of iterations, bayesLife's `store.e0.mcmc` stores each draw where bayesLife stores one);
* the trajectories of the female projection, the gap model's fit (hett's `tlm`) and the male
  trajectories, in copies of bayesLife's functions (`R/bayesLife-copies.R`) that are verbatim but
  for the lines marked `# lifexR`.

A lifexR run is therefore a bayesLife run in every respect but who did the arithmetic: bayesLife's
readers, plots, maps and tables work on it, and bayesLife alone can read and continue it. lifexR
adds two files of its own, which bayesLife does not read: `lifexR.json`, lifexR's record of what it
ran, and, with lifex's random streams, `lifexR-streams.json`, where each chain's streams stand
(below).

## What differs from bayesLife

* **The annual model only.** `annual = FALSE` (bayesLife's default, the five-year model) stops
  with a message; so do the other six functions on a five-year simulation. Call
  `bayesLife::run.e0.mcmc()` and the like for the five-year model.
* **Random numbers.** By default lifex draws from its own streams, seeded from R's generator, so
  `set.seed()` or a `seed` argument makes a run repeatable and the number of threads does not
  change it; results differ from bayesLife's as one bayesLife run differs from another with another
  seed. `lifexR.options(rng = "R")` uses R's generator in bayesLife's order: a sequential run then
  gives bayesLife's results for the same seed, every file the same (tested on Apple Silicon).
  `continue.e0.mcmc` goes on from each chain's stored state, exactly. With lifex's streams (the
  default) it also goes on with each chain's streams where they stood. So a run continued in
  steps stores the draws of one run without a stop, for every chain, in any R session and on any
  number of threads, `chain.ids` included. bayesLife's continuation does not restore the
  random-number state, so a continuation in a new R session is a valid continuation of the chain
  but draws other numbers than one run without a stop would (bayesLife issue #14). At the end of each chain lifexR writes where its streams stand to
  `lifexR-streams.json`, beside bayesLife's files, with the chain's seed, iteration, world
  parameters and country codes. A continuation uses that state only if it matches the chain as
  bayesLife stored it. Otherwise the chain starts new streams seeded from R's generator, as
  lifexR did before: a valid continuation, but other draws. That happens for a run that bayesLife
  made or advanced, a run made by an older lifexR, a step with `rng = "R"`, a call that was
  stopped part way, and populations added by `run.e0.mcmc.extra`. It prints nothing, as bayesLife
  prints nothing there; `lifexR.json` records it (`"streams": "new"`, and `"streams.why"`). With
  `rng = "R"` lifexR keeps no streams, and a continuation takes R's generator as it finds it, as
  bayesLife does; it gives the draws of one run only for one chain continued in its R session.
  One caveat in either mode: bayesLife also stores the last iteration of each step, so a step
  that ends between multiples of `thin` stores one draw more than one run does.
* **On Windows (and other systems than Apple Silicon).** lifex reproduces R's arithmetic on Apple
  Silicon, fused multiply-adds included. R on Windows rounds without them, and a few functions of
  a system's maths library can differ in the last bit, so on Windows the gap model's estimates by
  lifexR and by bayesLife agree to about seven significant digits rather than to the last bit (nlm
  stops, within its tolerances, at slightly different points), and `rng = "R"` does not reproduce
  bayesLife's runs file for file. Use lifex's own random streams there, the default: their results
  differ from bayesLife's as one bayesLife seed differs from another (lifex's
  `docs/performance.md`, measured on Apple Silicon; the sampler is the same on every system).
* **Threads, not workers.** `parallel = TRUE` and `nr.nodes` update the countries of each
  iteration on `nr.nodes` threads in the R process; no snowFT cluster is started.
* **Progress and warnings.** Progress lines are printed after each chunk of iterations, and
  bayesLife's warnings "Maximum iterations reached in rnorm.trunc" (and `rgamma.ltrunc`) come once
  per chunk with their count. With `verbose = TRUE`, `e0.jmale.estimate` prints lifex's fit, not
  hett's summary.
* **Not ported** (bayesLife's own code runs that step, with a one-line message):
  `e0.jmale.estimate` with `estDof.eq1 = FALSE`, other starting values or `constant.gap.eq2 =
  FALSE`; `e0.jmale.predict` with `resample.outrange = FALSE`.
* **Warnings of the gap model's fit.** bayesLife's `e0.jmale.estimate` can print warnings from
  hett's fit ("NaNs produced", from `log(dof)` at points the optimiser tries, and "NA/NaN replaced
  by maximum positive value"); lifexR's port reaches the same estimates without printing them.
* **Fixes, off by default:** `lifexR.options(fixes = list(...))` with `lower_bound`,
  `stop_negative_e0`, `gap_ref_year`, `gap_min_e0d75` and `gap_eq2_sigma_fallback` (bayesLife
  issues #9-#11), and `impute_male_beyond_projection` (not yet reported to bayesLife). Most
  repair a published behaviour that stops a run or leaves a value missing where the model has an
  answer; `stop_negative_e0` and `gap_ref_year` are alternatives to a choice bayesLife makes on
  purpose, which the MDMx project needed for its data (lifex's `docs/fidelity.md`, section 3).  By default, as
  in bayesLife, a female trajectory below e0 0 in the year before its last is `NaN` in its last
  year, with bayesLife's warning "NAs produced", and a country whose male e0 ends more years
  before the present year than the prediction projects stops the male projection with
  bayesLife's error.

## Telling a lifexR run apart

A lifexR run is a bayesLife run in every file bayesLife reads, so `summary()`, `print()` and the
plots do not say which made it. lifexR's own record does: lifexR ran at least one step of a run
folder (or its `predictions` folder) that has a file `lifexR.json`, and that file lists each step
it ran, with the engine, random numbers, threads and fixes, the times, and the versions of lifexR,
lifex, bayesLife, bayesTFR and R. Please mention it when you
report a problem, so that problems with lifexR do not reach bayesLife's authors.

## Which versions of bayesLife

lifexR copies some of bayesLife 5.3-1's R code and calls several of its internal functions and
bayesTFR's, so it is tied to the versions it was tested with, bayesLife 5.3-1 and bayesTFR 7.4-5.
An earlier bayesLife is refused when lifexR is installed or loaded (`Depends: bayesLife (>=
5.3-1)`). With a later bayesLife, or another bayesTFR, the start-up message says so and lifexR's
functions stop, unless `lifexR.options(allow.untested = TRUE)`. Each new release of bayesLife or
bayesTFR is followed by a lifexR release tested with it; `tools/copy_bayesLife.py` shows which of
lifexR's copies of bayesLife's code the new release changes.

## bayesLife behaviours you may meet

lifexR runs bayesLife's own R code, so it meets bayesLife's known problems as bayesLife does
(lifex's `docs/upstream-issues.md` lists them). Two that come up on short runs:

* `e0.diagnose` can stop with "Different number of variables in each chain": bayesTFR's
  Raftery-Lewis step fails when a parameter has not moved in some chain (bayesTFR issue #15), and
  in the annual model lambda_k often does not move at all (bayesLife issue #8). bayesLife's own
  runs stop there too.
* bayesLife's convergence rule (`iter = "auto"`) waits for k, which mixes very slowly in the
  annual model with many countries (bayesLife issue #8), so it can ask for far more iterations
  than are practical. lifex's guide (`docs/guide.md`, section 7) describes it.

## Installing

The packages are on the releases page of <https://github.com/sinafala/lifex>, with their
SHA-256 checksums in `SHA256SUMS`. For macOS on Apple Silicon and for Windows (x86_64) there is a
binary package for each R version it is built for, which installs without Rust
(`R.version.string` says which R you have):

| System | R 4.6 | R 4.5 |
|---|---|---|
| macOS, Apple Silicon | `lifexR_0.1.2-4.6.tgz` | `lifexR_0.1.2-4.5.tgz` |
| Windows, x86_64 | `lifexR_0.1.2-4.6.zip` | `lifexR_0.1.2-4.5.zip` |

The number after the dash is the R version; keep the file's name as it is, because R reads the
package's name from it.

```r
install.packages("bayesLife")                       # 5.3-1, with bayesTFR and wpp2019
install.packages("lifexR_0.1.2-4.6.tgz", repos = NULL, type = "binary")   # Windows: lifexR_0.1.2-4.6.zip
library(lifexR)
```

The source package (`lifexR_0.1.2.tar.gz`, self-contained: lifex and every Rust crate it uses are
inside, and it builds offline) installs on other systems and R versions with Rust installed by
<https://rustup.rs>:

```r
install.packages("lifexR_0.1.2.tar.gz", repos = NULL, type = "source")
```

On macOS and Linux the build finds `cargo` in `~/.cargo/bin` even when R does not have it on its
`PATH`. On Windows it needs Rtools (the version for your R), `cargo` on the `PATH` (as the Rust
installer leaves it) and the target Rtools links: `rustup target add x86_64-pc-windows-gnu`.

## Building the packages (in the lifex repository)

```sh
# the source package, and with --binary the binary package for this Mac's R
R_LIBS=~/Library/R/lifexR-dev/4.5 bash r/lifexR/tools/build-source.sh <output folder> --binary
# or install straight from the repository (fetches the crates; needs Rust)
R CMD INSTALL -l ~/Library/R/lifexR-dev/4.5 r/lifexR
```

The development library `~/Library/R/lifexR-dev/4.5` holds bayesLife 5.3-1, bayesTFR 7.4-5 and
wpp2019 1.1-1, installed from CRAN's tarballs (their MD5 checked against CRAN's index), and
lifexR; R's other packages come from R's own library, which lifexR's work never writes to.

`tools/copy_bayesLife.py` writes `R/bayesLife-copies.R` from bayesLife's source and stops at any
edit that no longer applies, so a new bayesLife release shows what to review.
`tools/extract_examples.R` writes bayesLife's examples into the tests.

## Tests

`R CMD check` runs them (`tests/testthat/`), and CI runs `R CMD check` on Apple Silicon
(`.github/workflows/lifexR.yml`) on a release tag or when started by hand:

* the seven functions have bayesLife's arguments and defaults; five-year runs stop with the
  message; a lifexR run has bayesLife's default sampler in its `meta` and is continued by
  bayesLife, and the other way round;
* bayesLife's documented examples: the 8 that run the MCMC stop as written (five-year) and run with
  `annual = TRUE`; the other 21 do with lifexR attached what they do with bayesLife;
* bayesLife's own tests of its runs in annual versions (`bayesLife-tests-annual.R`, each change
  marked), each passing under bayesLife and through lifexR;
* every reader, plot, table, converter, diagnostic, median adjustment and subnational function of
  bayesLife does on a lifexR run what it does on bayesLife's own run of the same settings;
* with lifex's streams, a run continued in steps (in other R sessions, on other threads, chain by
  chain with `chain.ids`) is one run without a stop: every file the same; without a state that
  matches the chain, a continuation starts new streams from R's generator;
* with `rng = "R"`, a sequential run (two chains, added countries, predictions with the male
  projection, a continuation) is bayesLife's for the same seed: every text file byte for byte,
  every `.rda` object identical but for the folder's path.

The examples and the same-seed comparison run when `NOT_CRAN=true` (as in CI; `R CMD check`
without it skips them), and `LIFEXR_LONG_TESTS=true` adds the longer checks.

## Authors and contributors

| Person | Roles | Affiliation, ORCID, contact |
|---|---|---|
| Samuel J. Clark | author, maintainer, copyright holder (aut, cre, cph) | Department of Sociology, The Ohio State University; ORCID [0000-0002-4929-6231](https://orcid.org/0000-0002-4929-6231); work@samclark.net |
| Hana Sevcikova, Adrian Raftery, Jennifer Chunn | copyright holders of bayesLife's R code that lifexR copies and of the bayesLife code that lifex-core ports (cph); not involved in lifexR | the authors of bayesLife 5.3-1 |
| Hana Sevcikova, Leontine Alkema, Peiran Liu, Adrian Raftery, Bailey Fosdick, Patrick Gerland | copyright holders of the bayesTFR code that lifex-core ports (cph); not involved in lifexR | the authors of bayesTFR 7.4-5 |
| Hana Sevcikova, Nan Li, Patrick Gerland | copyright holders of the MortCast code that lifex-core ports (cph); not involved in lifexR | the authors of MortCast 2.8-0 |
| Julian Taylor | copyright holder of the hett code that lifex-core ports (cph); not involved in lifexR | the author of hett 0.3-3 |
| Martyn Plummer, Nicky Best, Kate Cowles, Karen Vines, Deepayan Sarkar, Douglas Bates, Russell Almond, Arni Magnusson | copyright holders of the coda code that lifex-core ports (cph); not involved in lifexR | the authors of coda 0.19-4.1 |
| The R Core Team; Ross Ihaka, Robert Gentleman, The R Foundation, Saikat DebRoy, Makoto Matsumoto, Takuji Nishimura, B.D. Ripley, the Royal Statistical Society | copyright holders of the R code that lifex-core ports (cph); not involved in lifexR | R 4.5.3, as its source files name them (`COPYRIGHTS` lists the files) |
| The University of Tennessee and The University of Tennessee Research Foundation, The University of California Berkeley, The University of Colorado Denver | copyright holders of the reference BLAS routines that lifex-core ports (cph), under LAPACK's licence (in `COPYRIGHTS`); not involved in lifexR | the reference BLAS as R 4.5.3 ships it |

lifex-core is lifex's computational core, which lifexR's source package contains. The roles are
R's (aut, cre, cph), as in the DESCRIPTION file; the names are as the packages' DESCRIPTION files
and R's source files give them.

Developed with the assistance of Claude (Anthropic) as a research assistant; every scientific
decision is the author's, and the author reviewed everything it produced.

## Licence and credit

GPL-3. The R code in `R/bayesLife-copies.R` and the examples in `tests/testthat/examples-bayesLife/`
are bayesLife's, by Hana Ševčíková, Adrian Raftery and Jennifer Chunn (GPL-3), copied with the
changes marked. lifex-core, inside the source package, ports code from bayesLife, bayesTFR,
MortCast, hett, coda and R, and the reference BLAS routines R ships; `inst/COPYRIGHTS` (installed
as `COPYRIGHTS`) lists what comes from each, its copyright holders and its licence (GPL-3,
GPL ≥ 2, and LAPACK's modified BSD licence, which it reproduces). The methods are described in Raftery, Chunn, Gerland and Ševčíková (2013),
*Demography* 50(3), 777-801, and Raftery, Lalic and Gerland (2014), *Demographic Research* 30,
795-822.
