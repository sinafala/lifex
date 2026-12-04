#!/usr/bin/env bash
# lifex's own runs of every job of an MDMx batch (`lifex run-job`: lifex's chains, convergence
# loop, added populations, gap model and final forecast), each compared with R's stored forecast
# beside a yardstick: R's own chains forecast again with other trajectory seeds
# (`lifex forecast-from-r --seed`, which reproduces R exactly with R's seeds).  R's MCMC reruns,
# the full R-against-R yardstick, are a separate step (bench/r_rerun_mcmc.R).
# Writes only to <outdir> (outside the repository).
#
# Usage: bash bench/native_all.sh <batch results folder> <outdir> <chains folder> [<chains folder> ...]
set -uo pipefail
res=$1; out=$2; shift 2
mkdir -p "$out"
for d in "$res"/*/; do
    run=$(basename "$d")
    [ -f "$d/forecasts.csv" ] || continue
    [ -f "$out/$run/native/forecasts.csv" ] && { echo "$run: done before"; continue; }
    sim=""
    for c in "$@"; do [ -d "$c/$run/mc1" ] && { sim="$c/$run"; break; }; done
    mkdir -p "$out/$run"
    if ! target/release/lifex run-job --e0 "$d/female.tsv" --male "$d/male.tsv" --settings "$d/settings.json" \
        --threads 3 --out "$out/$run/native" > "$out/$run/native.log" 2>&1; then
        echo "$run: lifex run-job FAILED: $(tail -1 "$out/$run/native.log")"; continue
    fi
    echo "$run: $(tail -1 "$out/$run/native.log")"
    cands=("lifex=$out/$run/native/forecasts.csv")
    if [ -n "$sim" ]; then
        seed=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['seed'] + 7919)" "$d/settings.json")
        if target/release/lifex forecast-from-r --e0 "$d/female.tsv" --male "$d/male.tsv" --settings "$d/settings.json" \
            --r-sim "$sim" --seed "$seed" --threads 3 --out "$out/$run/r-same-chains" > "$out/$run/r-same-chains.log" 2>&1; then
            cands+=("r_same_chains=$out/$run/r-same-chains/forecasts.csv")
        fi
    fi
    Rscript --vanilla bench/forecast_yardstick.R "$d/forecasts.csv" "$out/$run/yardstick.csv" "${cands[@]}" > /dev/null 2>&1 \
        || echo "$run: yardstick failed"
done
