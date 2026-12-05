# Where to resume (5 December 2026)

Everything is committed on `main` (not pushed: pushed after review). The parity testing is finished:
`docs/parity-report.md` section 9 gives the evaluation's scores from lifex's forecasts and the stop rule's verdict.
**Verdict: lifex passes.** Nothing in its forecasts or scores differs from R by more than R differs from itself
without a match in R's own runs; three findings beyond a single R rerun are each matched (section 9.6).

Still running when this was committed (not needed for the verdict): R's seed + 4 rerun of US `full-1990` on the
M4 (`~/lifex-yardstick/usa1990-s4`, in its third convergence loop, its k block stuck: section 9.4), and on the M1
the waiting script `MDMx/work/lifex/scores/lane_usa1990.sh` (log `scores/logs/lane-usa1990.log`), which collects
R's seed + 2 to + 5 reruns when that run ends (`~/lifex-yardstick/usa1990-ALL-DONE`) and scores each; then
`python scores/f1990_summary.py scores` (MDMx's Python) prints the row for section 9.4's table. To drop it instead:
kill the script and the M4 job (`ssh m4`, `pkill -f usa1990`).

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

* Packaging lifex (`docs/plan-packaging.md`, merged into `main`). **Phase 1.1 is done** on branch `phase-1.1`
  (worktree `../lifex-phase1`; not pushed or merged): options and per-country bounds from settings, supplemental
  rows in the prepared data, constant variance in the trajectories, the model from parts and one country's
  trajectories, tested against R on synthetic data (`fixtures/make_fixtures_settings.R`, run with bayesLife in a
  private library). What it delivered and the API phases 1.2 and 3 build on: the plan, section 7, after the phase
  table. Next: phase 1.2 (the commands and the TOML file) and phase 3 (lifexR), side by side.
* Not yet shown (section 10): lifex's own runs of the other eight distinct WPP runs; the WPP book's HIV batch and
  the US book's national runs end to end.
* If MDMx's US book is ever rendered with lifex (or a second run of R), its recorded look readings change in their
  last digit (section 9.5).

## What may be deleted (Sam's rule: testing materials go once tested and summarised)

Nothing has been deleted. Safe to delete now that sections 6 and 9 are committed:

* **On the M4, all of `~/lifex-yardstick`** (5.4 GB): R's reruns (8 HMD jobs twice, 6 US runs, US
  `full-1990` four more times, WPP `full-2010`), the WPP forecast parity, a stale copy of lifex's binary and
  scripts, the queue scripts and logs. Everything was copied to the M1. (MDMx's own batches there are MDMx's
  records, not lifex's.)
* **On the M1, in `MDMx/work/lifex/`:** `scores/scratch/` (8.7 GB, R's MortCast work folders); `replay/`
  (589 MB) and `parity/` (372 MB, section 4); `mortcast-runjob/` and `mortcast/` (118 MB) and `forecast-from-r/`,
  `forecast-parity-*` (105 MB, section 5); `prepared-*` (13 MB, section 3); `bench/` (38 MB, section 7);
  `run-job/` (5 MB, superseded by `native-hmd/`); `yardstick-reruns*`, `logs/`, `chains-local/` (a link),
  `scores/determinism/`; and the chains of R's reruns, `r-reruns*/*/sims/` and `r-reruns*/*/*/sims/` (3.9 GB).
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
