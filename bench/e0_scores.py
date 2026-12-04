"""A sensitivity of the evaluation's e0 scores: the errors of R's stored forecasts and of lifex's
own runs (and of R's chains forecast again) against the e0 observed after each origin.

The observed e0 are those of the latest run's input files (female.tsv and male.tsv of a run whose
data reach the last year, for example HMD `full-2015`), matched by population name through each
run's codes.csv (the codes are numbered within each run), so the horizons stop there; years that MDMx
masked are missing in those files and are left out.  This is not MDMx's chapter 12 (which scores
schedules and other families in its own life table); it checks only that lifex's forecasts score as
R's do.

Usage: python3 -I bench/e0_scores.py <R batch results> <native outdir> <observed run folder> <out csv>
Writes per run and candidate the mean absolute error of the median, the mean error, and the
coverage of the 80 % and 95 % intervals, by sex and horizon band, and prints a pooled summary.
"""

import csv
import os
import sys
from collections import defaultdict

res, nat, obs_dir, out = sys.argv[1:5]


def read_e0(path):
    """country_code -> {year: e0} from a bayesLife e0 file (tab-separated, NA missing)."""
    with open(path, encoding="utf-8", newline="") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    head = rows[0]
    years = [(j, int(h)) for j, h in enumerate(head) if h.isdigit() and len(h) == 4]
    ic = head.index("country_code")
    data = {}
    for r in rows[1:]:
        code = int(float(r[ic]))
        data[code] = {y: float(r[j]) for j, y in years if r[j] not in ("NA", "")}
    return data


def read_codes(folder):
    """country_code -> population name (codes.csv; the codes are numbered within each run)."""
    with open(os.path.join(folder, "codes.csv"), encoding="utf-8", newline="") as f:
        return {int(float(r["country_code"])): r["pop"] for r in csv.DictReader(f)}


obs_names = read_codes(obs_dir)
obs = {sex: {obs_names[c]: v for c, v in read_e0(os.path.join(obs_dir, f"{sex}.tsv")).items()}
       for sex in ("female", "male")}


def read_fc(path):
    with open(path, encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["sex"] in ("female", "male")]


acc = defaultdict(lambda: [0, 0.0, 0.0, 0, 0])  # n, sum abs, sum err, in80, in95
rows_out = []
for run in sorted(os.listdir(nat)):
    rfile = os.path.join(res, run, "forecasts.csv")
    if not os.path.exists(rfile):
        continue
    with open(os.path.join(res, run, "settings.json"), encoding="utf-8") as f:
        origin = int(__import__("json").load(f)["origin"])
    names = read_codes(os.path.join(res, run))
    cands = {"R": rfile, "lifex": os.path.join(nat, run, "native", "forecasts.csv"),
             "r_same_chains": os.path.join(nat, run, "r-same-chains", "forecasts.csv")}
    for name, path in cands.items():
        if not os.path.exists(path):
            continue
        per = defaultdict(lambda: [0, 0.0, 0.0, 0, 0])
        for r in read_fc(path):
            code, year, sex = int(float(r["country_code"])), int(float(r["year"])), r["sex"]
            o = obs[sex].get(names[code], {}).get(year)
            if o is None or year <= origin:
                continue
            h = year - origin
            band = "1-15" if h <= 15 else "16-50"
            med = float(r["median"])
            e = med - o
            in80 = float(r["q10"]) <= o <= float(r["q90"])
            in95 = float(r["q025"]) <= o <= float(r["q975"])
            for k in ((run, name, sex, band), ("all", name, sex, band)):
                a = per[k] if k[0] == run else acc[k]
                a[0] += 1
                a[1] += abs(e)
                a[2] += e
                a[3] += in80
                a[4] += in95
        for (rr, nm, sex, band), a in per.items():
            rows_out.append([rr, nm, sex, band, a[0], a[1] / a[0], a[2] / a[0], a[3] / a[0], a[4] / a[0]])
with open(out, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["run", "candidate", "sex", "band", "cells", "mae", "mean_error", "cover80", "cover95"])
    for r in rows_out:
        w.writerow(r)
    for (rr, nm, sex, band), a in sorted(acc.items()):
        w.writerow([rr, nm, sex, band, a[0], a[1] / a[0], a[2] / a[0], a[3] / a[0], a[4] / a[0]])
print("pooled over runs: candidate, sex, band, cells, MAE, mean error, 80 % and 95 % coverage")
for (rr, nm, sex, band), a in sorted(acc.items(), key=lambda kv: (kv[0][2], kv[0][3], kv[0][1])):
    print(f"{nm:14s} {sex:6s} {band:5s} {a[0]:6d} {a[1] / a[0]:.4f} {a[2] / a[0]:+.4f} "
          f"{a[3] / a[0]:.3f} {a[4] / a[0]:.3f}")
# per run: how often lifex's MAE is above R's, and the largest difference beside R's same chains
by = defaultdict(dict)
for r in rows_out:
    by[(r[0], r[2], r[3])][r[1]] = r[5]
d_l = [v["lifex"] - v["R"] for v in by.values() if "lifex" in v and "R" in v]
d_s = [v["r_same_chains"] - v["R"] for v in by.values() if "r_same_chains" in v and "R" in v]
if d_l:
    print(f"per run, sex and band: lifex's MAE minus R's: mean {sum(d_l) / len(d_l):+.4f}, "
          f"largest |difference| {max(abs(x) for x in d_l):.4f} ({len(d_l)} cells)")
if d_s:
    print(f"per run, sex and band: R's same chains' MAE minus R's: mean {sum(d_s) / len(d_s):+.4f}, "
          f"largest |difference| {max(abs(x) for x in d_s):.4f} ({len(d_s)} cells)")
