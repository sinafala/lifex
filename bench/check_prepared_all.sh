#!/usr/bin/env bash
# Compares lifex's data preparation with bayesLife's on every run of an MDMx batch folder
# (results/<run>/female.tsv, locations.tsv and settings.json): bayesLife builds each run's meta
# from the file it read (bench/r_dump_prepared.R --file), and `lifex check-prepared` compares.
# Writes only to <outdir> (outside the repository).
#
# Usage: bash bench/check_prepared_all.sh <batch results folder> <outdir>
set -uo pipefail
res=$1; out=$2
mkdir -p "$out"
pass=0; fail=0
for d in "$res"/*/; do
    run=$(basename "$d")
    [ -f "$d/female.tsv" ] && [ -f "$d/settings.json" ] || continue
    start=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['start_year'])" "$d/settings.json")
    present=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['origin'])" "$d/settings.json")
    Rscript --vanilla bench/r_dump_prepared.R --file "$d/female.tsv" "$d/locations.tsv" "$start" "$present" "$out/$run" > "$out/$run.r.log" 2>&1
    if line=$(target/release/lifex check-prepared --e0 "$d/female.tsv" --start "$start" --present "$present" --r-dldata "$out/$run/r_dldata.csv" 2>&1); then
        pass=$((pass + 1)); echo "$run ok: $line"
    else
        fail=$((fail + 1)); echo "$run FAILED: $line"
    fi
done
echo "runs identical: $pass; runs that differ: $fail"
