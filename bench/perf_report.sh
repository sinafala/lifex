#!/usr/bin/env bash
# The runs behind docs/performance.md: bayesLife 5.3-1, lifexR (both random-number modes) and the
# lifex program on bayesLife's bundled wpp2019, annual model, at bayesLife's default length (3 chains
# of 160,000 iterations, thin 10), with e0.predict's burn-in of 10,000, 2,000 trajectories to 2100 and
# the male projection.  Then bench/perf_summarise.R: the times, the same-seed comparison (lifexR with
# rng = "R" against bayesLife, file by file) and the seed-to-seed comparison of the forecasts.
#
#   R_LIBS=<library with bayesLife 5.3-1 and lifexR> bash bench/perf_report.sh <outdir> <lifex program> [iter]
#
# Needs a Mac with at least 8 free cores (an Apple M4 Max here: 12 performance cores).  The four
# long runs go side by side (bayesLife on one core, bayesLife on three, twice, and the same-seed
# lifexR run: 8 cores); when the shorter three have finished, the lifexR and lifex runs go one after
# another, beside bayesLife's one-core run.  Writes only to <outdir>.
set -uo pipefail
out=$1; lifex=$2; iter=${3:-160000}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
out=$(cd "$out" && pwd)
"$lifex" --version > "$out/lifex-version.txt" 2>&1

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

echo "start $(date '+%F %T')" >> "$out/status.txt"
run_r bayesLife-1core-s1 bayesLife lifex 1 1 & seq_pid=$!
run_r lifexR-rngR-1core-s1 lifex R 1 1 & p1=$!
run_r bayesLife-3cores-s2 bayesLife lifex 3 2 & p2=$!
run_r bayesLife-3cores-s3 bayesLife lifex 3 3 & p3=$!
wait "$p1" "$p2" "$p3"

run_r lifexR-1core-s11 lifex lifex 1 11
run_r lifexR-3cores-s12 lifex lifex 3 12
run_r lifexR-3cores-s13 lifex lifex 3 13
run_r lifexR-3cores-s14 lifex lifex 3 14
run_cli lifex-1core-s21 1 21
run_cli lifex-3cores-s22 3 22
wait "$seq_pid"

Rscript --vanilla "$here/perf_summarise.R" "$out" > "$out/summary.txt" 2>&1
echo "summary exit $? $(date '+%F %T')" >> "$out/status.txt"
