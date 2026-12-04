#!/usr/bin/env bash
# The R-against-R yardstick: MDMx's own bayesLife driver (R/bayeslife_forecast.R of a batch) on one
# of the batch's jobs, with the seed moved by <seed offset>, its chains in <outdir>/<run>/sims
# (never in the batch's own sims).  Run it where the batch is (MDMx's M4), for example
#   nohup caffeinate -ims taskpolicy -a bash r_rerun_job.sh <batch> <outdir> full-1955 1 < /dev/null &
# Then copy back <outdir>/<run>/work/*.csv and <outdir>/<run>/sims, and forecast the rerun's chains
# with unrelated trajectory seeds (`lifex forecast-from-r --seed`; bench/yardstick_reruns.sh).
# The driver forecasts chain c with set.seed(seed + c), so with a small offset the rerun's own
# forecast shares trajectory streams with the stored run's.
#
# Usage: bash r_rerun_job.sh <batch folder> <outdir> <run> <seed offset>
set -euo pipefail
export PATH="/Library/Frameworks/R.framework/Resources/bin:/usr/local/bin:/opt/homebrew/bin:$PATH"
B=$1; Y=$2; run=$3; off=$4
w=$Y/$run/work; mkdir -p "$w"
for f in female.csv male.csv locations.csv codes.csv; do cp "$B/jobs/$run/$f" "$w/"; done
Rscript --vanilla -e 'a <- commandArgs(TRUE); s <- jsonlite::fromJSON(a[1]); s$seed <- s$seed + as.integer(a[3]); s$sim_dir <- a[2]; jsonlite::write_json(s, a[4], auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null")' \
    "$B/jobs/$run/settings.json" "$Y/$run/sims" "$off" "$w/settings.json"
Rscript --vanilla "$B/R/bayeslife_forecast.R" "$w" > "$Y/$run/run.log" 2>&1 && touch "$Y/$run/DONE" || touch "$Y/$run/FAILED"
