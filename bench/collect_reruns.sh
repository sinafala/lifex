#!/usr/bin/env bash
# Copies R's reruns back from the M4 (made by bench/r_rerun_job.sh) and forecasts each rerun's
# chains with lifex: with R's seeds (seed + OFFSET; must equal the rerun's own forecast) and with
# unrelated seeds (forecast-indep/, for bench/yardstick_reruns.sh).  Writes only to <outdir>.
#
# Usage: [OFFSET=n] bash bench/collect_reruns.sh <batch results folder> <M4 rerun folder> <outdir> <run>...
#   e.g. bash bench/collect_reruns.sh <US results> lifex-yardstick/usa <MDMx>/work/lifex/r-reruns-usa full-2005
# OFFSET is the seed offset the rerun was made with (default 1: bench/r_rerun_job.sh's); each offset gets its own
# unrelated trajectory seed.
set -uo pipefail
res=$1; remote=$2; out=$3; shift 3
off=${OFFSET:-1}
for r in "$@"; do
    D=$out/$r; mkdir -p "$D/sims"
    rsync -a -e "ssh -o BatchMode=yes -o ConnectTimeout=30" "m4:$remote/$r/work/" "$D/" --include='*.csv' --include='*.txt' --exclude='*' \
        || { echo "$r: copy failed"; continue; }
    rsync -a -e "ssh -o BatchMode=yes -o ConnectTimeout=30" "m4:$remote/$r/sims/" "$D/sims/" || { echo "$r: chains copy failed"; continue; }
    d=$res/$r
    s1=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['seed'] + int(sys.argv[2]))" "$d/settings.json" "$off")
    s2=$(python3 -I -c "import json,sys; print(json.load(open(sys.argv[1]))['seed'] + 15485863 + 1000003 * (int(sys.argv[2]) - 1))" "$d/settings.json" "$off")
    target/release/lifex forecast-from-r --e0 "$d/female.tsv" --male "$d/male.tsv" --settings "$d/settings.json" \
        --r-sim "$D/sims" --seed "$s1" --threads 3 --out "$D/forecast-own-seed" > /dev/null 2>&1 || echo "$r: forecast with R's seeds failed"
    Rscript --vanilla bench/compare_forecasts.R "$D/forecasts.csv" "$D/forecast-own-seed/forecasts.csv" | tail -3 | sed "s/^/$r /"
    target/release/lifex forecast-from-r --e0 "$d/female.tsv" --male "$d/male.tsv" --settings "$d/settings.json" \
        --r-sim "$D/sims" --seed "$s2" --threads 3 --out "$D/forecast-indep" > /dev/null 2>&1 || echo "$r: independent forecast failed"
done
