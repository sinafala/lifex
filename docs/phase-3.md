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

ACCEPTANCE

## Speed

SPEED

## Found on the way

FOUND
