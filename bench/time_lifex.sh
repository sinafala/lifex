#!/usr/bin/env bash
# Times lifex's MCMC at equal iterations with R (bench/r_time_mcmc.R): bayesLife's wpp2019 data
# (600 iterations) and, if given, an HMD job (3,000 iterations), with both kernels, one thread,
# and four threads updating the countries in parallel; then longer runs for stable estimates.
# Writes only to <outdir> (outside the repository).
#
# Usage: bash bench/time_lifex.sh <outdir> [<hmd e0.tsv> <start> <present>]
set -euo pipefail
out=$1
lx=target/release/lifex
mkdir -p "$out"
run() {  # name, args...
    local name=$1; shift
    echo "== $name"
    "$lx" mcmc --chains 1 --seed 1 --thin 20 --out "$out/$name" "$@" 2>&1 | grep -E "chain 1|wall"
}
W="--e0 fixtures/wpp2019_e0F_annual.csv --start 1950 --present 2020"
run wpp-600-fast-1t $W --iter 600
run wpp-600-exact-1t $W --iter 600 --kernel exact
run wpp-600-fast-4t $W --iter 600 --threads 4 --parallel-countries
run wpp-6000-fast-1t $W --iter 6000
run wpp-6000-fast-4t $W --iter 6000 --threads 4 --parallel-countries
if [ $# -ge 4 ]; then
    H="--e0 $2 --start $3 --present $4"
    run hmd-3000-fast-1t $H --iter 3000
    run hmd-3000-exact-1t $H --iter 3000 --kernel exact
    run hmd-3000-fast-4t $H --iter 3000 --threads 4 --parallel-countries
    run hmd-30000-fast-1t $H --iter 30000
    run hmd-30000-fast-4t $H --iter 30000 --threads 4 --parallel-countries
fi
