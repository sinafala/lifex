# Where to resume (4 December 2026, afternoon)

Everything is committed on `main`; the commits of 4 December afternoon are not pushed (CI was
green on macOS, Linux and Windows at `02da430`). The `mortcast` branch is merged (its worktree
removed, the branch kept). Nothing runs on the M1.

## Done

* R's `nlm`, `lgammafn` and LINPACK least squares: the gap model is bit-identical to R.
* MortCast 2.8-0 and the Raftery-Lewis diagnostic (from the `mortcast` branch); `run-job` reports
  Raftery-Lewis as MDMx does and, with `--rates`, writes MortCast's schedules.
* `docs/parity-report.md`: exact pieces; forecasts from R's chains exact on 48 HMD, 6 US and all
  11 distinct WPP runs (of 14: three are copies); MortCast exact on 48 HMD and 14 WPP runs;
  Raftery-Lewis equal to R's last check on 65 runs; lifex's own runs against R and against R's
  reruns (8 HMD, all 6 US); the e0 errors; speed.
* `bench/r_gap_estimates.R` applies MDMx's whole gap-patch rule (BL-5 and BL-19), so R's gap
  estimates of WPP `win-2005` and `win-2010` no longer fail (their chains copied from the M4 to
  `MDMx/work/lifex/r-chains-wpp`); `lifex forecast-from-r` writes the reference year it used to
  `gap.csv` (it wrote 1953 in those two runs); `bench/summarise_native.py` reads lifex's run times
  from the native outputs when summarising R's reruns.
* `docs/upstream-issues.md` links the issues and comments posted on 4 December.

## Still running on the M4 (it needs nothing from the M1)

* `~/lifex-yardstick/wpp/full-2010`: R's rerun (seed + 1) of WPP `full-2010`, started about 06:40
  on 4 December with `caffeinate -ims taskpolicy -a`, about 14 hours, so done this evening
  (`DONE` or `FAILED` in that folder; R's log `run.log` there).

## To resume (with the M4 reachable)

1. Check: `ssh m4 'ls ~/lifex-yardstick/wpp/full-2010; tail -3 ~/lifex-yardstick/wpp/full-2010/run.log'`.
2. WPP `full-2010`'s rerun as the yardstick (`<WPP results>` below):
   `bash bench/collect_reruns.sh <WPP results> lifex-yardstick/wpp <MDMx>/work/lifex/r-reruns-wpp full-2010`
   (copies its files and chains, about 1.2 GB, some 20 minutes over ssh, and forecasts them with R's seeds, which must equal
   the rerun's own forecast, and with unrelated seeds), then
   `bash bench/yardstick_reruns.sh <WPP results> <MDMx>/work/lifex/native-wpp/runs <MDMx>/work/lifex/r-reruns-wpp <MDMx>/work/lifex/yardstick-reruns-wpp`
   and `python3 -I bench/summarise_native.py <MDMx>/work/lifex/yardstick-reruns-wpp <...>/summary.csv <WPP results> <MDMx>/work/lifex/native-wpp/runs`.
   Add a WPP rerun table to the report's section 6 (one run, beside the three-run table there) and
   take the item off sections 1 and 9.
3. Left after that: the evaluation's scores in full (MDMx's Python; the e0 errors are done), and
   lifex's own runs of the other eight distinct WPP runs if wanted (section 9).

`<WPP results>` is `MDMx-wpp/work/companion-wpp/bayeslife/chapter-12-input/results`; the US results
are `MDMx-USA/work/companion-usa/bayeslife/chapter-12-input/results`. Local outputs and their index:
`MDMx/work/lifex/README.md`.
