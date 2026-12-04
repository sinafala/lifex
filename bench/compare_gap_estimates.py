"""Compares lifex's gap-model estimates with R's, value by value (both files: name,value).

Usage: python3 -I bench/compare_gap_estimates.py <R file> <lifex file> <run> <summary csv>
Appends one row per run to the summary: the number of values, how many are identical, the
largest relative difference.  Prints the same line.

Two conventions differ and are not counted as differences: with MDMx's BL-6 patch, R's file
holds eq1.e0d75 = 0 where lifex leaves the dropped coefficient out; and where equation 2's sigma
cannot be estimated, R's file holds NaN and lifex the substituted value (0.3429213, as MDMx's
driver substitutes it).
"""

import csv
import os
import sys


def read(path):
    with open(path, encoding="utf-8", newline="") as f:
        return {r["name"]: float(r["value"]) for r in csv.DictReader(f)}


r_file, l_file, run, summary = sys.argv[1:5]
r, lx = read(r_file), read(l_file)
FALLBACK = 0.3429213
notes = []
if r.get("eq1.e0d75") == 0.0 and "eq1.e0d75" not in lx:
    del r["eq1.e0d75"]
    notes.append("e0d75 dropped (BL-6)")
if r.get("eq2.sigma") is not None and r["eq2.sigma"] != r["eq2.sigma"] and lx.get("eq2.sigma") == FALLBACK:
    r["eq2.sigma"] = FALLBACK
    notes.append("eq2 sigma substituted")
names = sorted(set(r) | set(lx))
missing = [n for n in names if n not in r or n not in lx]
same = sum(1 for n in names if n in r and n in lx and r[n] == lx[n])
worst = max((abs(lx[n] - r[n]) / abs(r[n]) if r[n] != 0 else abs(lx[n])
             for n in names if n in r and n in lx), default=0.0)
new = not os.path.exists(summary)
with open(summary, "a", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    if new:
        w.writerow(["run", "values", "identical", "max_rel", "missing", "notes"])
    w.writerow([run, len(names), same, repr(worst), ";".join(missing), ";".join(notes)])
print(f"{run} gap estimates: {same} of {len(names)} identical, largest relative difference {worst:.2e}"
      + (f", missing {missing}" if missing else "") + (f" ({'; '.join(notes)})" if notes else ""))
