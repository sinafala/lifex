# Where to resume (4 December 2026)

Everything is committed and pushed on `main` (CI green on macOS, Linux and Windows). The
`mortcast` branch is merged (its worktree removed, the branch kept). Nothing runs on the M1.

## Done

* R's `nlm`, `lgammafn` and LINPACK least squares: the gap model is bit-identical to R.
* MortCast 2.8-0 and the Raftery-Lewis diagnostic (from the `mortcast` branch); `run-job` reports
  Raftery-Lewis as MDMx does and, with `--rates`, writes MortCast's schedules.
* `docs/parity-report.md`: exact pieces; forecasts from R's chains exact on 48 HMD, 6 US and
  3 WPP runs; MortCast exact on 48 HMD and 14 WPP runs; Raftery-Lewis equal to R's last check on
  57 runs; lifex's own runs against R and against R's reruns (8 HMD, 3 US); the e0 errors; speed.

## Still running on the M4 when the M1 left (they need nothing from the M1)

All under `~/lifex-yardstick/` on the M4 (outside MDMx), started with `caffeinate -ims taskpolicy -a`:

* `usa/full-2005`, `usa/full-2010`, `usa/full-2015`: R's reruns (seed + 1) of the last three US
  runs, about 45 minutes each, three at a time (`queue_usa.sh`; `usa/ALL-DONE` when finished).
* `wpp/full-2010`: R's rerun of WPP `full-2010`, about 14 hours (`DONE` or `FAILED` when finished).
* `wpp-parity/` (log `wpp-parity.log`): `bench/forecast_parity_all.sh` with `GAP=own` on the 8 WPP
  runs whose chains are on the M4 (full-1985, full-2000, win-1990 ... win-2015). At 07:29, 4 of 8
  were done, every forecast, gap estimate and Raftery-Lewis result identical to R's.

## To resume (with the M4 reachable)

1. Check: `ssh m4 'ls ~/lifex-yardstick/usa ~/lifex-yardstick/wpp/full-2010; tail ~/lifex-yardstick/wpp-parity.log'`.
2. WPP forecast parity on the M4's 8 runs: copy `~/lifex-yardstick/wpp-parity/{summary,gap_parity,raftery_parity}.csv`
   to `MDMx/work/lifex/forecast-parity-own-wpp-m4/` and add the counts to the parity report (sections 1, 5 and
   the Raftery-Lewis table): WPP then covers 11 of 14 runs (`full-1990`, `full-1995`, `win-1985` have no chains
   on either Mac).
3. The last three US reruns: `bash bench/collect_reruns.sh <US results> lifex-yardstick/usa
   <MDMx>/work/lifex/r-reruns-usa full-2005 full-2010 full-2015`, then
   `bash bench/yardstick_reruns.sh <US results> <MDMx>/work/lifex/native-usa <MDMx>/work/lifex/r-reruns-usa
   <MDMx>/work/lifex/yardstick-reruns-usa` and `python3 -I bench/summarise_native.py` on it; replace the
   three-run US table in the report's section 6.
4. WPP `full-2010`: the same with `lifex-yardstick/wpp` and the WPP results folder, against
   `<MDMx>/work/lifex/native-wpp/runs`; add a WPP rerun table to section 6.
5. Left after that: the evaluation's scores in full (MDMx's Python; the e0 errors are done).

`<US results>` is `MDMx-USA/work/companion-usa/bayeslife/chapter-12-input/results`; the WPP results are
`MDMx-wpp/work/companion-wpp/bayeslife/chapter-12-input/results`. Local outputs and their index:
`MDMx/work/lifex/README.md`.
