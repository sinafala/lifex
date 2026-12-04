"""Pools the per-run yardsticks of bench/native_all.sh into one table.

For each candidate (lifex's own run; R's chains forecast again with other trajectory seeds), sex,
horizon band and quantile: the runs compared, the cells, the mean over cells of the absolute
difference from R's stored forecast (cell-weighted across runs), the mean signed difference, the
largest absolute difference and the share of cells within MDMx's tolerances (0.1 years for the
median, 0.2 for the other points).  Also, per run, lifex's convergence loops and run time from
its native.log.

Usage: python3 -I bench/summarise_native.py <outdir> <out csv> [<R batch results folder> [<native outdir>]]
<outdir> is bench/native_all.sh's output, or bench/yardstick_reruns.sh's.  With R's results folder,
the runs table also has R's loops and seconds (diagnostics.csv, timing.csv) beside lifex's
(<run>/native/diagnostics.csv and timing.csv, read from <outdir> or, when given, from
<native outdir>: yardstick_reruns.sh's output holds the yardsticks only).
"""

import csv
import glob
import os
import sys
from collections import defaultdict

root, out = sys.argv[1:3]
rres = sys.argv[3] if len(sys.argv) > 3 else None
native = sys.argv[4] if len(sys.argv) > 4 else root


def loops_seconds(folder):
    """The convergence loops (largest `loop` in diagnostics.csv) and seconds (timing.csv)."""
    try:
        with open(os.path.join(folder, "diagnostics.csv"), encoding="utf-8", newline="") as f:
            loops = max(int(float(r["loop"])) for r in csv.DictReader(f))
        with open(os.path.join(folder, "timing.csv"), encoding="utf-8", newline="") as f:
            secs = sum(float(r["seconds"]) for r in csv.DictReader(f))
        return loops, secs
    except (OSError, ValueError, KeyError):
        return None, None
acc = defaultdict(lambda: {"runs": 0, "cells": 0, "abs": 0.0, "signed": 0.0, "max": 0.0, "within": 0.0})
runs = []
for y in sorted(glob.glob(os.path.join(root, "*", "yardstick.csv"))):
    run = os.path.basename(os.path.dirname(y))
    runs.append(run)
    with open(y, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            k = (r["candidate"], r["sex"], r["band"], r["quantile"])
            n = int(r["cells"])
            a = acc[k]
            a["runs"] += 1
            a["cells"] += n
            a["abs"] += float(r["mean_abs"]) * n
            a["signed"] += float(r["mean_signed"]) * n
            a["max"] = max(a["max"], float(r["max_abs"]))
            a["within"] += float(r["within_tol"]) * n
with open(out, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["candidate", "sex", "band", "quantile", "runs", "cells", "mean_abs", "mean_signed",
                "max_abs", "within_tol"])
    for k in sorted(acc):
        a = acc[k]
        w.writerow([*k, a["runs"], a["cells"], f"{a['abs'] / a['cells']:.5f}",
                    f"{a['signed'] / a['cells']:.5f}", f"{a['max']:.4f}", f"{a['within'] / a['cells']:.5f}"])
rows = []
for run in runs:
    ll, ls = loops_seconds(os.path.join(native, run, "native"))
    rl, rs = loops_seconds(os.path.join(rres, run)) if rres else (None, None)
    rows.append((run, ll, ls, rl, rs))
with open(out.replace(".csv", "-runs.csv"), "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["run", "lifex_loops", "lifex_seconds", "r_loops", "r_seconds"])
    w.writerows(rows)
tl = sum(r[2] or 0 for r in rows)
tr = sum(r[4] or 0 for r in rows)
same = sum(1 for r in rows if r[1] is not None and r[1] == r[3])
print(f"{len(runs)} runs pooled; lifex {tl / 3600:.2f} hours in all"
      + (f", R {tr / 3600:.2f} hours; the same number of loops in {same} runs" if rres else ""))
