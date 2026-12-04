#!/usr/bin/env bash
# The full yardstick on the runs that R reran with another seed (MDMx's driver, whole run):
# for each run with <reruns>/<run>/forecasts.csv, the differences from R's stored forecast of
# lifex's own run, R's rerun, and R's chains forecast with other trajectory seeds
# (bench/native_all.sh's outputs).  Writes <out>/<run>/yardstick.csv, for
# bench/summarise_native.py.  Writes only to <out> (outside the repository).
#
# MDMx's driver forecasts chain c with set.seed(seed + c), so a rerun with seed + 1 shares two of
# its three chains' trajectory streams with the stored run, which makes it look closer than it is.
# Where <reruns>/<run>/forecast-indep/forecasts.csv exists (the rerun's chains forecast by
# `lifex forecast-from-r --seed` with an unrelated seed; lifex reproduces R's forecast from given
# chains exactly), that is used instead.
#
# Usage: bash bench/yardstick_reruns.sh <batch results folder> <native outdir> <reruns folder> <out>
set -uo pipefail
res=$1; nat=$2; rer=$3; out=$4
for d in "$rer"/*/; do
    run=$(basename "$d")
    [ -f "$d/forecasts.csv" ] && [ -f "$nat/$run/native/forecasts.csv" ] || continue
    mkdir -p "$out/$run"
    rr="$d/forecasts.csv"
    [ -f "$d/forecast-indep/forecasts.csv" ] && rr="$d/forecast-indep/forecasts.csv"
    cands=("lifex=$nat/$run/native/forecasts.csv" "r_rerun=$rr")
    [ -f "$nat/$run/r-same-chains/forecasts.csv" ] && cands+=("r_same_chains=$nat/$run/r-same-chains/forecasts.csv")
    Rscript --vanilla bench/forecast_yardstick.R "$res/$run/forecasts.csv" "$out/$run/yardstick.csv" "${cands[@]}" > /dev/null 2>&1 \
        && echo "$run: done" || echo "$run: yardstick failed"
done
