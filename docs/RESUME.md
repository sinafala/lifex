# Where to resume (5 December 2026)

Everything is committed on `main` (not pushed: pushed after review). The parity testing is finished:
`docs/parity-report.md` section 9 gives the evaluation's scores from lifex's forecasts and the stop rule's verdict.
**Verdict: lifex passes.** Nothing in its forecasts or scores differs from R by more than R differs from itself
without a match in R's own runs; three findings beyond a single R rerun are each matched (section 9.6).

Nothing runs for lifex on the M1 or the M4. R's last rerun (seed + 4 of US `full-1990`, four loops) finished
after the verdict was written and is in section 9.4's table; it confirms the verdict.

## Done

* Every deterministic piece of bayesLife 5.3-1, its gap model, MortCast 2.8-0's `mortcast()` and the
  Raftery-Lewis check is exact (sections 3 and 5); the sampler is R's (section 4).
* The forecasts from R's chains are exact on all 48 HMD, 6 US and 11 distinct WPP runs (section 5).
* lifex alone against R and against R's reruns, forecast by forecast: 48 HMD, 6 US and 3 WPP runs; R's
  reruns of 8 HMD jobs (twice), all 6 US runs and WPP `full-2010` (section 6).
* The evaluation's scores (section 9): `bench/ch12_scores.py` runs each MDMx book's chapter 12 read only with
  lifex's forecasts, or R's reruns', in place of R's; it reproduces every published number of the three
  chapters from R's forecasts; `bench/ch12_compare.py` and `bench/ch12_verdict.py` summarise. Outputs in
  `MDMx/work/lifex/scores/` (its `README.md`).

## Next

* **Phase 1.2 to 1.4 built on branch `phase-1-cli`** (worktree `../lifex-cli`, 5 December; the plan,
  section 7, after the phase table): the program's commands, TOML settings, run folder, fixes and
  `lifex check`; the guide, formats, fidelity notes and changelog; version 0.1.0 and the release
  workflow (a draft release only on a tag; `release-check/<name>` rehearses it). Not merged, no tag,
  no release. Left for the gate: the independent check of the guide (`docs/brief-independent-check.md`,
  for the coordinator to run), then the merge (Sam's word), then a tag and the draft release (Sam's
  word). CI is green on macOS, Linux and Windows at `443ec40` (run 47573369703), and the release
  rehearsal (branch `release-check/phase-1-cli`, run 47573371575) built, tested and packaged all four
  targets; its archives are that run's artifact `lifex-release`. R fixtures of this phase: `fixtures/make_fixtures_cli.R` (a private library with bayesLife
  5.3-1 from the CRAN tarballs in MDMx's `work/rust-scoping/src/`).
* Packaging lifex (`docs/plan-packaging.md`). **Phase 1.1 is done and merged into `main`** (5 December):
  options and per-country bounds from settings, supplemental rows in the prepared data, constant variance in the
  trajectories, the model from parts and one country's trajectories, tested against R on synthetic data
  (`fixtures/make_fixtures_settings.R`, run with bayesLife in a private library). What it delivered and the API
  phases 1.2 and 3 build on: the plan, section 7, after the phase table. Next: phase 1.2 (the commands and the
  TOML file) and phase 3 (lifexR), side by side.
* **Phase 3, lifexR 0.1, is done on branch `phase-3-lifexr`** (5 December; pushed for CI, not merged; record
  `docs/phase-3.md`). `r/lifexR/` masks bayesLife's seven compute functions; bayesLife's own R code does the inputs
  and outputs, lifex the loops. Acceptance: bayesLife's examples and run tests (annual versions) pass through
  lifexR; every reader, plot and table does on lifexR's runs what it does on bayesLife's; with `rng = "R"` a
  sequential run is bayesLife's for the same seed, every file; with lifex's streams three lifexR runs of wpp2019
  annual are within bayesLife's own seed-to-seed spread (three bayesLife runs; no bias). CI green on Apple Silicon.
  Speed on wpp2019 annual: MCMC 24x bayesLife on one
  thread, 60x on four; the female projection 35x; the male projection 2.1x (bayesTFR's ASCII conversion is 87 % of
  it). The development library is `~/Library/R/lifexR-dev/4.5` (bayesLife 5.3-1, bayesTFR 7.4-5, wpp2019 1.1-1 from
  CRAN's tarballs, and lifexR); build with `bash r/lifexR/tools/build-source.sh <out> --binary`. For Sam: the
  projection's edge case (lifex errors where R gives NaN in the last year; `docs/phase-3.md`, "Found on the way").
  Core changes are additive (listed there). Next: phase 4 (for Hana) after Sam's review and the merge.
* Not yet shown (section 10): lifex's own runs of the other eight distinct WPP runs; the WPP book's HIV batch and
  the US book's national runs end to end.
* If MDMx's US book is ever rendered with lifex (or a second run of R), its recorded look readings change in their
  last digit (section 9.5).

## What may be deleted (Sam's rule: testing materials go once tested and summarised)

**Deleted on 5 December 2026** (M1: 24 GB → 9.5 GB in `MDMx/work/lifex/`; M4: `~/lifex-yardstick`, 4.9 GB), everything in the first two items below except `m4-lifex-yardstick-rest/` (5 MB), kept because it holds the settings and inputs of the R reruns that are kept.  The list as it stood:

* **On the M4, all of `~/lifex-yardstick`** (4.9 GB, 10,583 files): R's reruns (8 HMD jobs twice, 6 US runs,
  US `full-1990` four more times, WPP `full-2010`), the WPP forecast parity, a stale copy of lifex's binary and
  scripts, the queue scripts and logs. Every file has an identical copy on the M1 (checked by MD5 on
  5 December): the reruns in `r-reruns*/`, the parity in `forecast-parity-own-wpp-m4/`, and the 191 files the
  collection scripts did not take (each rerun's `settings.json`, `.tsv` inputs, `run.log` and `DONE`; the
  scripts, logs and the binary's copy) in `m4-lifex-yardstick-rest/` (5 MB), with their checksums in
  `scores/m4-check/`. (MDMx's own batches on the M4 are MDMx's records, not lifex's.)
* **On the M1, in `MDMx/work/lifex/`:** `scores/scratch/` (8.8 GB, R's MortCast work folders); `replay/`
  (589 MB) and `parity/` (372 MB, section 4); `mortcast-runjob/` and `mortcast/` (118 MB) and `forecast-from-r/`,
  `forecast-parity-*` (105 MB, section 5); `prepared-*` (13 MB, section 3); `bench/` (38 MB, section 7);
  `run-job/` (5 MB, superseded by `native-hmd/`); `yardstick-reruns*`, `logs/`, `chains-local/` (a link),
  `scores/determinism/`, `scores/m4-check/`; the chains of R's reruns, `r-reruns*/*/sims/` and
  `r-reruns*/*/*/sims/` (4.4 GB); and, once the M4's copy is gone or not wanted, `m4-lifex-yardstick-rest/`.
* **Keep while the packaging work needs them:** `r-chains/` (4.7 GB) and `r-chains-wpp/` (4.0 GB), R's stored
  chains (copies of MDMx's batches on the M4), the fixtures of `lifex forecast-from-r`, exact to R's 15 digits;
  lifex's own runs (`native-hmd/`, `native-usa/`, `native-wpp/`, `scores/lifex-seeds-*`, 80 MB), which
  `run-job` reproduces byte for byte from the same seed; R's reruns without their chains (their forecasts and
  run files, a few MB: the R-against-R yardstick, some 60 hours of R to remake).
* **Keep until Sam has read section 9:** `scores/` but its scratch (about 0.7 GB, mostly per-point frames).

`<WPP results>` is `MDMx-wpp/work/companion-wpp/bayeslife/chapter-12-input/results`; the US results are
`MDMx-USA/work/companion-usa/bayeslife/chapter-12-input/results`; the HMD's
`MDMx/work/bayeslife/chapter-12-input/results`. Local outputs and their index: `MDMx/work/lifex/README.md` and
`MDMx/work/lifex/scores/README.md`.
