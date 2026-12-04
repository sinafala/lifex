#!/usr/bin/env bash
# Recomputes MDMx's final forecast of every run of a batch from R's stored chains
# (`lifex forecast-from-r`, with R's gap estimates from bench/r_gap_estimates.R) and compares it
# with R's forecasts.csv.  Writes only to <outdir> (outside the repository).
#
# Usage: bash bench/forecast_parity_all.sh <batch results folder> <outdir> <patches file> \
#            <chains folder> [<chains folder> ...]
# With GAP=own, lifex estimates the gap model itself (no --gap-estimates); R's estimates are still
# computed, and lifex's are compared with them value by value (gap_parity.csv in <outdir>).
# lifex's Raftery-Lewis result on R's chains is compared with the R driver's last check
# (raftery_parity.csv).
# Each run's chains are looked for as <chains folder>/<run> in the folders given, in order.
set -uo pipefail
res=$1; out=$2; patches=$3; shift 3
mkdir -p "$out"
summary="$out/summary.csv"; rm -f "$summary"
for d in "$res"/*/; do
    run=$(basename "$d")
    [ -f "$d/forecasts.csv" ] || continue
    sim=""
    for c in "$@"; do [ -d "$c/$run/mc1" ] && { sim="$c/$run"; break; }; done
    if [ -z "$sim" ]; then echo "$run: no chains"; continue; fi
    origin=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['origin'])" "$d/settings.json")
    mkdir -p "$out/$run"
    Rscript --vanilla bench/r_gap_estimates.R "$sim" "$d/male.tsv" "$d/locations.tsv" "$out/$run/r_gap_estimates.csv" \
        "$patches" "$d/female.tsv" "$origin" > "$out/$run/r_gap.log" 2>&1 || { echo "$run: R gap estimates failed"; continue; }
    gaparg=(--gap-estimates "$out/$run/r_gap_estimates.csv")
    [ "${GAP:-r}" = own ] && gaparg=()
    if target/release/lifex forecast-from-r --e0 "$d/female.tsv" --male "$d/male.tsv" --settings "$d/settings.json" \
        --r-sim "$sim" ${gaparg[@]+"${gaparg[@]}"} --threads 3 --out "$out/$run" > "$out/$run/lifex.log" 2>&1; then
        [ -f "$out/$run/raftery.csv" ] && python3 -I bench/compare_raftery.py "$d/diagnostics.csv" \
            "$out/$run/raftery.csv" "$run" "$out/raftery_parity.csv"
        if [ "${GAP:-r}" = own ]; then
            python3 -I bench/compare_gap_estimates.py "$out/$run/r_gap_estimates.csv" "$out/$run/gap_estimates.csv" \
                "$run" "$out/gap_parity.csv"
        fi
        Rscript --vanilla bench/compare_forecasts.R "$d/forecasts.csv" "$out/$run/forecasts.csv" "$summary" "$run" | tail -3 | sed "s/^/$run /"
    else
        echo "$run: lifex FAILED: $(tail -1 "$out/$run/lifex.log")"
    fi
done
