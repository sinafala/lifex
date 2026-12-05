#!/usr/bin/env bash
# The seed-to-seed comparison of the plan's section 6: three bayesLife runs and three lifexR runs
# (lifex's streams) of wpp2019, annual model, each with its own seed, forecast and compared as R
# is compared with itself (bench/lifexR_spread_compare.R).  The bayesLife runs go in parallel R
# processes (one chain after another in each, as bayesLife's parallel = FALSE), the lifexR runs
# one after another on four threads.  Writes only to <outdir>.
#
# Usage: R_LIBS=<library with bayesLife 5.3-1 and lifexR> bash bench/lifexR_spread.sh <outdir> [iter]
set -uo pipefail
out=$1; iter=${2:-20000}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out"
for s in 1 2 3; do
  mkdir -p "$out/bayesLife-$s"
  Rscript --vanilla "$here/lifexR_spread.R" bayesLife "$s" "$iter" "$out/bayesLife-$s" \
    > "$out/bayesLife-$s/log.txt" 2>&1 &
done
for s in 11 12 13; do
  mkdir -p "$out/lifex-$s"
  Rscript --vanilla "$here/lifexR_spread.R" lifex "$s" "$iter" "$out/lifex-$s" > "$out/lifex-$s/log.txt" 2>&1
done
wait
Rscript --vanilla "$here/lifexR_spread_compare.R" "$out" | tee "$out/compare.txt"
