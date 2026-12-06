#!/usr/bin/env bash
# More runs for the seed-to-seed comparison of docs/performance.md, in the folder of
# bench/perf_report.sh: six more bayesLife runs, made by lifexR with R's random numbers (rng = "R",
# chains one after another), which gives bayesLife's own run for the same seed file for file
# (perf_report.sh's same-seed comparison shows it at this length), side by side on six cores; and,
# beside them, five more lifexR runs with lifex's streams and three more runs of the lifex
# program, each on three threads, one after another (nine cores in all).  Their times are left out
# of the report's timing table (label "-extra-"): they ran side by side.
#
#   R_LIBS=<library with bayesLife 5.3-1 and lifexR> bash bench/perf_more_seeds.sh <outdir> <lifex program> [iter]
set -uo pipefail
out=$1; lifex=$2; iter=${3:-160000}
here=$(cd "$(dirname "$0")" && pwd)
out=$(cd "$out" && pwd)

run_r() {  # label engine rng cores seed
    mkdir -p "$out/$1"
    Rscript --vanilla "$here/perf_run.R" "$1" "$2" "$3" "$4" "$5" "$iter" "$out/$1" \
        > "$out/$1/log.txt" 2>&1
    local s=$?
    echo "$1 exit $s $(date '+%F %T')" >> "$out/status.txt"
}
run_cli() {  # label threads seed
    mkdir -p "$out/$1"
    bash "$here/perf_cli.sh" "$lifex" "$1" "$2" "$3" "$iter" "$out/$1" > "$out/$1/log.txt" 2>&1
    local s=$?
    echo "$1 exit $s $(date '+%F %T')" >> "$out/status.txt"
}

echo "more seeds start $(date '+%F %T')" >> "$out/status.txt"
pids=()
for s in 4 5 6 7 8 9; do
    run_r "bayesLife-extra-rngR-s$s" lifex R 1 "$s" & pids+=($!)
done
for s in 15 16 17 18 19; do run_r "lifexR-extra-3cores-s$s" lifex lifex 3 "$s"; done
for s in 23 24 25; do run_cli "lifex-extra-3cores-s$s" 3 "$s"; done
wait "${pids[@]}"

Rscript --vanilla "$here/perf_summarise.R" "$out" > "$out/summary.txt" 2>&1
echo "summary exit $? $(date '+%F %T')" >> "$out/status.txt"
