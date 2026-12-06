# Phase 3: lifexR 0.1, the record

5 December 2026, branch `phase-3-lifexr` (from `main` at `39ae650`). What was built, how it was
checked and what was measured. Every run here is on bayesLife's bundled `wpp2019` (annual model)
or on synthetic data; nothing from the HMD, WPP's raw files or UNAIDS.

## What exists

`r/lifexR/` is an R package (extendr 0.9.0) that depends on bayesLife and masks seven of its
functions with versions of the same names, arguments and defaults. bayesLife's own R code reads
the inputs and writes the outputs; lifex runs the loops.

| Part | Where | What it does |
|---|---|---|
| The sampler hook | `R/mcmc.R` | `run.e0.mcmc` and `continue.e0.mcmc` call bayesLife's own with `lifexR.e0.mcmc.sampling` as `mcmc.options$estimation.function`. lifex runs a chunk of `buffer.size` stored draws; bayesLife's `store.e0.mcmc` stores each where bayesLife's `store.sample.to.disk` does. bayesLife's default sampler goes back into the saved meta and the options when the call ends, also after an error (`on.exit`). |
| The copies | `R/bayesLife-copies.R`, written by `tools/copy_bayesLife.py` | `run.e0.mcmc.extra`, `e0.mcmc.run.chain.extra`, `e0.mcmc.sampling.extra`, `e0.predict`, `e0.predict.extra`, `run.e0.projection.for.all.countries`, `make.e0.prediction`, `e0.jmale.estimate`, `e0.jmale.predict`, `.do.e0.jmale.predict.extra`, `.do.jmale.predict`: bayesLife 5.3-1's code verbatim but for the 77 lines marked `# lifexR`. They run in an environment whose parent is bayesLife's namespace (`R/zzz.R`), so they call bayesLife's internal functions under their own names and the other copies where bayesLife's code calls one. The tool stops at any edit that no longer applies, so a new bayesLife release shows what to review. |
| The bridge | `R/engine.R` | `lifexR.options` (engine, rng, threads, kernel, fixes, allow.untested); the annual-only errors; the version check; the fallback rule; bayesLife's meta to lifex's inputs (`get.DLdata.for.estimation`, `meta$country.bounds`, `meta$mcmc.options` flattened); random numbers; `lifexR.json`. |
| Rust entry points | `src/rust/src/lib.rs` | a chain in chunks (`lx_chain_new`, `lx_chain_advance`); the added countries from given world parameters (`lx_extra_*`); one country's trajectories; hett's `tlm`; one country's male trajectories; `lifexR.json`. lifex's streams (seeded from R's generator) or R's `.Random.seed` in and out. |
| Build | `src/Makevars`, `tools/build-source.sh` | `R CMD INSTALL r/lifexR` from the repository (cargo fetches the crates; `~/.cargo/bin` is added to `PATH`). The script makes a self-contained source package (lifex-core by `cargo package`, every crate vendored into `vendor.tar.xz`, an offline build) and, with `--binary`, the binary package for this Mac's R. |
| Docs | `README.md`, `vignettes/lifexR.Rmd`, `man/` | the package, the seven functions, `lifexR.options`; the vignette "lifexR in place of bayesLife". |
| CI | `.github/workflows/lifexR.yml` | the source package built and `R CMD check`ed on Apple Silicon (the macos-latest runner) with R 4.5.3, bayesTFR 7.4-5 and bayesLife 5.3-1 (MD5 checked against CRAN's index). |

### lifex-core: what changed (additive)

| API | What |
|---|---|
| `mcmc::ChainRunner::resume` | a chain at a given state after `iter` iterations, no draw stored |
| `mcmc::ChainRunner::advance_to(model, end, last)` | iterations up to `end`, storing at multiples of `thin` and at `last` (the chain's final iteration), so chunks store exactly bayesLife's draws; `advance` unchanged |
| `mcmc::ChainRunner::take_draws` | the draws stored since the last call |
| `rrng::RRng::from_r_seed`, `to_r_seed`, `RSeedError`, `R_DEFAULT_KINDS` | R's generator in and out as `.Random.seed` |
| `extra::update_extra` | the added populations' updates from given world parameters; `sample_extra_chain` now calls it (same draws) |
| `gap::male_path` | one male trajectory of `.do.jmale.predict`, taken out of `predict_male` (unchanged results) |
| `VERSION` | lifex-core's version |

Tested in `crates/core/tests/lifexr_api.rs` (R's `.Random.seed` from `fixtures/r_random_seed.csv`,
written by `fixtures/make_fixtures_rseed.R`); every earlier test passes unchanged.

## Acceptance (plan, section 6)

| Criterion (section 6) | How | Result |
|---|---|---|
| bayesLife's documented examples run through lifexR | `tests/testthat/test-examples.R`: the examples of all 29 help pages with examples (`tools/extract_examples.R`, `\dontrun` included), each in its own R process | the 8 that call lifexR's functions (all on the five-year default) stop with the annual-only message as written and run with `annual = TRUE` added (the two that compute on bayesLife's bundled five-year run use a short annual run instead); the other 21 do with lifexR attached exactly what they do with bayesLife alone |
| bayesLife's own tests | `bayesLife-tests-annual.R`, `test-bayesLife-tests.R`: `test.run.annual.simulation` unchanged; `test.estimate.mcmc`, `test.run.mcmc.simulation.auto`, `test.estimate.mcmc.with.overwrites`, `test.imputation`, `test.reproduce.simulation` in annual versions, each change marked | each passes under bayesLife itself and through lifexR (lifexR: 0.6 to 18 s each; bayesLife: 2 to 58 s) |
| Readers, plots, tables | `test-readers.R`: every class (ii) and (i-b) function on a lifexR run, and on bayesLife's own run of the same settings | each does the same on both (succeeds, or fails with the same message: `compute.residuals` fails on any annual run with missing e0, `e0.map` and `e0.map.gvis` need rworldmap and googleVis, which are not installed); the plots, `*.plot.all`, converters, stores, median adjustments and annual subnational projections succeed |
| Same seed, same results (`rng = "R"`, sequential) | `test-replay.R`: bayesLife and lifexR each in its own R process, seed 17: 2 chains of 30 iterations (thin 3), `run.e0.mcmc.extra` (900, 908), `e0.predict` with the male projection (12 trajectories), `continue.e0.mcmc` | **every file identical**: all text files (traces, ASCII trajectories, summaries) byte for byte, every `.rda` object identical but for the folders' paths (Apple Silicon) |
| Within R's seed-to-seed spread (`rng = "lifex"`) | `bench/lifexR_spread.sh`: three bayesLife and three lifexR runs of wpp2019 annual (3 chains x 20,000 iterations, thin 10, burn-in 10,000, 2,000 trajectories to 2100, both sexes), compared pairwise | **within it** (below) |
| Speed | `bench/lifexR_speed.R` | below |
| CI | `.github/workflows/lifexR.yml` (macos-latest, Apple Silicon, R 4.5.3, `NOT_CRAN=true`) | green at `b355876`: `R CMD check` status 1 NOTE (below), tests 2,209 passed, 0 failed, 1 skipped (the long test); the lifex workspace's own CI (three systems) green too |
| `R CMD check` | the source package, built offline from a fresh `CARGO_HOME` | tests OK; 1 NOTE: bayesLife's and bayesTFR's internals called with `:::`, most of them inside bayesLife's own copied code (for CRAN later) |
| Data | | only bayesLife's bundled `wpp2019`, its bundled templates and synthetic data |

Also tested (`test-api.R`): the seven functions have bayesLife's formals; a lifexR run has
bayesLife's default sampler in its meta and options after the call, also after an error inside the
sampler; bayesLife continues a lifexR run and lifexR a bayesLife run; `engine = "bayesLife"`; the
version check; the fallback rule (with the results bayesLife's own); snowFT's arguments ignored with
a message; `rng = "R"` refused with `parallel = TRUE`; the gap model's estimates identical to
bayesLife's.  `test-fixes.R`: `lower_bound` bounds every projected year (the imputed ones too) and
is recorded in lifexR.json; `gap_ref_year`, `gap_min_e0d75` and `gap_eq2_sigma_fallback` change
what they name; with no fix the estimates are bayesLife's.

### The seed-to-seed comparison

Three bayesLife runs (seeds 1 to 3) and three lifexR runs (lifex's streams, four threads, seeds 11
to 13) of wpp2019, annual model, 3 chains of 20,000 iterations each (thin 10), predicted with a
burn-in of 10,000 and 2,000 trajectories to 2100, female and male.  For each pair of runs, the mean
absolute difference of a quantile of e0 over the countries and years of a horizon band
(`docs/lifexR-spread-wpp2019.csv`, from `bench/lifexR_spread_compare.R`; derived from wpp2019 only).
The median, in years (mean over the pairs, and their range):

| Sex | Years ahead | bayesLife vs bayesLife (3 pairs) | lifexR vs bayesLife (9 pairs) | lifexR vs lifexR (3 pairs) |
|---|---|---|---|---|
| female | 1-15 | 0.043 (0.018-0.057) | 0.031 (0.018-0.054) | 0.023 (0.018-0.026) |
| female | 16-50 | 0.061 (0.038-0.076) | 0.051 (0.037-0.073) | 0.045 (0.038-0.051) |
| female | 51-80 | 0.072 (0.055-0.084) | 0.064 (0.053-0.077) | 0.060 (0.052-0.066) |
| male | 1-15 | 0.046 (0.021-0.061) | 0.034 (0.021-0.058) | 0.026 (0.021-0.029) |
| male | 16-50 | 0.073 (0.043-0.093) | 0.062 (0.043-0.091) | 0.056 (0.044-0.064) |
| male | 51-80 | 0.080 (0.059-0.095) | 0.075 (0.062-0.093) | 0.070 (0.061-0.078) |

In all 30 cells of the full table (two sexes, five quantiles from 2.5 % to 97.5 %, three bands),
the mean difference between a lifexR run and a bayesLife run is smaller than the mean difference
between two bayesLife runs and never above their largest pair (in 7 cells it is below even their
smallest); the largest single lifexR-bayesLife pair is at most 1.8 % above the largest
bayesLife-bayesLife pair of its cell.  The signed difference of the median,
lifexR minus bayesLife, is at most 0.008 years on average (sd 0.18 to 0.33 over countries, years
and pairs): no bias.  bayesLife's runs spread wider than lifexR's because one of them (seed 3)
differs from all five other runs (0.044 to 0.057 on the female median, 1-15 years), while
bayesLife's seeds 1 and 2 and the three lifexR runs agree with one another within 0.018 to 0.027:
at 20,000 iterations that run is most likely still in a slow excursion of the world parameters
(bayesLife issue #8: lambda_k and k can stay put for long stretches), a property of the sampler,
which lifex shares draw for draw (the parity report, section 4).  Not checked further.  The six runs took 68 minutes of MCMC and 21 of prediction each in
bayesLife (three R processes at once), 1.4 and 1.0 minutes in lifexR.

## Speed

`bench/lifexR_speed.R` on this Mac (M1 Max), wpp2019, annual model, 180 estimation countries;
every engine on its own run with the same settings, the projections on the same chains (a lifexR
run of 3 x 20,000 iterations):

| Step | bayesLife | lifexR, 1 thread | lifexR, 4 threads | lifexR, `rng = "R"` |
|---|---|---|---|---|
| `run.e0.mcmc`, 3 chains x 2,000 iterations, thin 10 | 380 s | 16.0 s (23.7x) | 6.3 s (60x) | 67 s (5.7x) |
| the same, extrapolated to a chain of 160,000 iterations | 2.81 h | 0.12 h | 0.05 h | 0.50 h |
| `run.e0.mcmc.extra` (900, 908) | 0.49 s | 0.13 s | 0.11 s | 0.16 s |
| `e0.predict`, 2,000 trajectories to 2100, female | 982 s | 27.9 s (35x) | | 27.5 s (36x) |
| `e0.jmale.predict` (its default `save.as.ascii = 1000`) | 328 s | 155 s (2.1x) | | 160 s (2.1x) |

What stays in R (the plan's R-overhead risk), from lifexR.json's split of each chain and from
`Rprof`:

* **The MCMC:** bayesLife's storage of the draws takes 1.0 s of the 15.5 s that the sampler took
  for 600 stored draws (thin 10), and 9.6 s of 58.8 s for 6,000 (about 1.6 ms per stored draw for
  180 countries): 6 to 16 % of the time at one to four threads.  The plan's estimate of about 30 s
  per chain of 160,000 iterations holds (16,000 draws x 1.6 ms = 26 s against lifex's 131 s on
  four threads), so on four threads lifexR's MCMC is about 60 times bayesLife's (60x measured at
  2,000 iterations, 64x extrapolated to 160,000), below the CLI's 76.
* **The male projection:** 87.5 % of lifexR's 153 s is bayesTFR's `do.convert.trajectories`
  (`store.traj.ascii`, which grows a table with `rbind` in a loop) writing 1,000 ASCII trajectories
  per country, the default of `e0.jmale.predict`; bayesLife spends the same.  lifex's part is 1.9 s.
  Without the conversion (`save.as.ascii = 0`, as `e0.predict` calls it) the male step is about
  19 s against bayesLife's 194 s (10x).  A faster `store.traj.ascii` in bayesTFR would help bayesLife's
  users as much as lifexR's (a candidate for the list of section 8).
* **The female projection:** lifexR's 28 s are bayesLife's own setup, quantiles and files.

## Found on the way

* **lifex-core's projection and R differ in one case (a method question, below).**  When a
  trajectory falls below e0 0 at the second-to-last projected year, R's
  `generate.e0.trajectory` returns NaN for the last year with the warning "NAs produced" (the
  spread look-up gives NA, `rnorm` returns NaN, and no later step calls the compiled `g.dl6`),
  and `e0.predict` goes on, its quantiles ignoring the NaN; lifex stops the prediction with an
  error, as R does when the trajectory falls below 0 earlier.  Checked with R's generator (seed 10
  of a search, `x = (10, 40, 10, 20, 0.2, 0.05)`, `l.start = 1`, `kap = 3`, 4 years): R gives
  `1.05 0.64 -2.47 NaN`, lifex an error.  It predates lifexR (`projection::generate_trajectory`
  looks the spread up before each step) and shows only where bayesLife issue #9 bites.
  **Resolved after the merge (5 December 2026, Sam's rule: faithful by default):** lifex and
  lifexR now leave the last year NaN with R's warning, and the male projection stops where
  bayesLife's does; the error is the fix `stop_negative_e0` (`docs/fidelity.md`, section 2;
  `tests/testthat/test-negative.R`: with `rng = "R"` every trajectory, summary, warning and the
  male step's error are bayesLife's; since the same day the error's call too, and R's generator
  after it, as for the male stop below).
* **A country whose male e0 ends more years before the present year than projected.**
  bayesLife's `.do.jmale.predict` weights the male years it fills by a vector with one value per
  projected year, so it stops at such a country ("missing value where TRUE/FALSE needed"); lifexR
  ran bayesLife's filling but passed the NA gap to lifex and wrote NaN male trajectories.
  **Resolved 5 December 2026 (faithful by default):** where the gap is NA, bayesLife's own first
  step of the first trajectory raises R's error, message and call; the fix
  `impute_male_beyond_projection` fills every year with weight 1 (`docs/fidelity.md`, section 2;
  `tests/testthat/test-male-imputation.R`: with `rng = "R"` the error, R's generator after it and
  the trajectories written are bayesLife's, and with the fix the male prediction is bayesLife's
  with its weights extended).
* **bayesLife 5.3-1 cannot merge a user's e0 file with WPP's data in an annual run.**  bayesTFR's
  `get.observed.time.matrix.and.regions` stops with "missing value where TRUE/FALSE needed" for
  bayesLife's five-year template, for a file of `last.observed` only and for an annual file alike
  (`run.e0.mcmc(annual = TRUE, my.e0.file = ...)` with WPP's data, `run.e0.mcmc.extra(my.e0.file
  = ...)`, `e0.predict.extra(my.e0.file = ...)` for a male file).  An annual run from user files
  alone (`use.wpp.data = FALSE`, MDMx's way) works.  bayesLife's own tests of these cases are
  five-year only; lifexR fails as bayesLife does.  Not reported upstream.
* **bayesLife's `compute.residuals` fails on an annual run with missing e0** (here the aggregates
  900 and 908): `g.dl6` is called on NA.  lifexR's runs behave the same.
* **bayesTFR's `store.traj.ascii` dominates the male projection's time** (above).
* **Two runs of bayesLife in one R session differ in their meta** (bayesLife #18: the first run's
  starting values stay in the options), so the same-seed test runs each engine in its own process.
