#!/usr/bin/env bash
# One run of the lifex program for the performance report (bench/perf_report.sh): the same data and
# settings as bench/perf_run.R (wpp2019 through bayesLife's own interpolation, examples/wpp2019;
# 3 chains of <iter> iterations, thin 10; predictions with burn-in 10,000, or half the chain if
# shorter, 2,000 trajectories, to 2100, with the male projection), timed by the wall clock.
# Writes <out>/time.csv, <out>/quantiles.csv (female and male, perf_run.R's layout) and the run
# folder <out>/run.
#
#   bash bench/perf_cli.sh <lifex program> <label> <threads> <seed> <iter> <out>
set -euo pipefail
lifex=$1; label=$2; threads=$3; seed=$4; iter=$5; out=$6
here=$(cd "$(dirname "$0")" && pwd)
ex=$(cd "$here/../examples/wpp2019" && pwd)
mkdir -p "$out"
out=$(cd "$out" && pwd)
burnin=$(( iter / 2 < 10000 ? iter / 2 : 10000 ))
cat > "$out/run.toml" <<TOML
[data]
female = "$ex/e0F.txt"
male = "$ex/e0M.txt"
start_year = 1950
present_year = 2020

[mcmc]
nr_chains = 3
iter = $iter
thin = 10
seed = $seed
threads = $threads

[predict]
end_year = 2100
burnin = $burnin
nr_traj = 2000

[output]
dir = "$out/run"
TOML
rm -rf "$out/run"
t0=$(python3 -I -c 'import time; print(time.time())')
"$lifex" run --config "$out/run.toml" > "$out/lifex.log" 2>&1
t1=$(python3 -I -c 'import time; print(time.time())')
python3 -I - "$out" "$label" "$threads" "$seed" "$iter" "$t0" "$t1" <<'PY'
import csv, json, sys, pathlib
out, label, threads, seed, iter_, t0, t1 = sys.argv[1:]
out = pathlib.Path(out)
man = json.loads((out / "run" / "manifest.json").read_text())
rows = [dict(label=label, engine="lifex program", rng="lifex", cores=threads, seed=seed,
             iter=iter_, step="run (all steps)", seconds=float(t1) - float(t0))]
for s in man.get("steps", []):
    if "seconds" in s:
        rows.append(dict(label=label, engine="lifex program", rng="lifex", cores=threads,
                         seed=seed, iter=iter_, step=s.get("command", s.get("step", "?")),
                         seconds=s["seconds"]))
with open(out / "time.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
q = []
for sex, code in (("female", "F"), ("male", "M")):
    p = out / "run" / "predictions" / sex / "quantiles.csv"
    with open(p) as f:
        for r in csv.DictReader(f):
            q.append(dict(sex=code, country=r["country_code"], quantile=r["quantile"],
                          year=r["year"], e0=r["e0"]))
with open(out / "quantiles.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["sex", "country", "quantile", "year", "e0"])
    w.writeheader(); w.writerows(q)
print(f"{label}: {float(t1) - float(t0):.1f} s")
PY
