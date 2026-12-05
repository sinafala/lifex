#!/usr/bin/env bash
# MortCast parity: R's MortCast (MDMx's own R/mortcast_schedules.R) and `lifex mortcast` on the
# same work folders (made by bench/mortcast_inputs.py), then bench/compare_mortcast.py.
#
#   bash bench/mortcast_parity_all.sh <folder of run folders> <MDMx root> [parallel runs, default 2]
#
# R writes into each run folder (mx.csv, failures.csv, warnings.csv, sessionInfo.txt), then the same
# MortCast calls at full precision (bench/r_mortcast_17.R: mx17.csv), lifex into its subfolder
# lifex/; times.csv records the seconds of R's script and of lifex.  The folders hold data derived
# from the HMD or WPP: keep them outside the lifex repository.
set -euo pipefail
export PATH="/Library/Frameworks/R.framework/Resources/bin:/usr/local/bin:/opt/homebrew/bin:$PATH"
IN=$(cd "$1" && pwd)
MDMX=$(cd "$2" && pwd)
J=${3:-2}
HERE=$(cd "$(dirname "$0")/.." && pwd)
LIFEX="$HERE/target/release/lifex"
[ -x "$LIFEX" ] || { echo "build lifex first: cargo build --release" >&2; exit 1; }

one() {
    d=$1
    t0=$(python3 -c 'import time; print(time.time())')
    if ! Rscript --vanilla "$MDMX/R/mortcast_schedules.R" "$d" > "$d/r-stdout.txt" 2> "$d/r-stderr.txt"; then
        echo "R failed in $d: $(tail -3 "$d/r-stderr.txt")" >&2
    fi
    t1=$(python3 -c 'import time; print(time.time())')
    if ! "$LIFEX" mortcast "$d" --profile mdmx --out "$d/lifex" 2> "$d/lifex-stderr.txt"; then
        echo "lifex failed in $d: $(tail -3 "$d/lifex-stderr.txt")" >&2
    fi
    t2=$(python3 -c 'import time; print(time.time())')
    Rscript --vanilla "$HERE/bench/r_mortcast_17.R" "$d" 2>> "$d/r-stderr.txt" || echo "R (17 digits) failed in $d" >&2
    python3 -c "print('$(basename "$d")', round($t1 - $t0, 3), round($t2 - $t1, 3), sep=',')" > "$d/times.txt"
}
export -f one
export MDMX LIFEX HERE
find "$IN" -mindepth 1 -maxdepth 1 -type d | sort | xargs -P "$J" -I{} bash -c 'one "$@"' _ {}
{ echo "run,r_seconds,lifex_seconds"; cat "$IN"/*/times.txt; } > "$IN/times.csv"
python3 "$HERE/bench/compare_mortcast.py" "$IN"
