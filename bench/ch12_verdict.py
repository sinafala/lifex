"""The stop rule on the evaluation's scores: lifex's bayesLife against R's, beside R against itself.

Reads runs of bench/ch12_scores.py on one MDMx book (the reference and the variants named below) and prints
aggregate tables for the parity report (no per-population values):

1. the printed numbers of chapter 12 that move from the reference, by kind;
2. the overall comparisons: the largest change of any entry's share of first places and of its mean rank;
   the headline comparison's shares;
3. the scaled losses of the bayesLife entries (each measure divided by the naive's) in every overall
   comparison: mean and largest absolute change;
4. per run, each measure's mean over the run's scored points: the mean absolute change over the jobs R
   reran, and a job-level statistic (the mean over measures of the relative change) compared between lifex
   and R's rerun by a permutation test (lifex's other seeds, where given, are exchangeable with the rerun
   under the hypothesis that lifex is R).

Usage: python ch12_verdict.py --book <dir> --ref reference --all lifex:rsame --matched lifex8:rerun8:rsame8
       [--seeds lifex8,seed101,seed202,seed303] [--runs full-1920,...] [--out <csv dir>]
``--all`` names the variant with lifex on every run and R's same chains on every run; ``--matched`` lifex,
R's rerun and R's same chains on the jobs R reran (``--runs``).  Folder names are under ``--book``.
"""

import argparse
import itertools
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--book", required=True)
ap.add_argument("--ref", default="reference")
ap.add_argument("--all", default="")
ap.add_argument("--matched", default="")
ap.add_argument("--seeds", default="")
ap.add_argument("--runs", default="")
ap.add_argument("--all-runs", default="", help="the runs lifex replaced in --all (default: every run)")
ap.add_argument("--out")
args = ap.parse_args()
B = Path(args.book)
MEAS = ["mae:female", "mae:male", "mae:gap", "rmse:sexdiff_dx", "rmse:schedule_dx", "mae:e65female", "mae:e65male",
        "wis:female", "wis:male"]
SMAA = re.compile(r"^ev(Wpp|Usa)?(First|Rank|Place)")
BL = re.compile(r"Bl(All|Win|[A-Z]|$)")
TIMING = re.compile(r"(Seconds|Minutes|Hours|Runtime|RunTime|Machine|Time[A-Z]|Time$|Speed)")


def macros(v):
    return json.loads((B / v / "macros.json").read_text(encoding="utf-8"))


def overall(v):
    return json.loads((B / v / "overall.json").read_text(encoding="utf-8"))


def per_run(v):
    x = pd.read_parquet(B / v / "frames" / "VALS.parquet")
    x = x[x["method"].astype(str).str.contains("bayesLife")]
    x = x.assign(run=np.where(x["method"].astype(str).str.contains("50"), "win", "full") + "-" + x["origin"].astype(str))
    return x.groupby("run")[[m for m in MEAS if m in x.columns]].mean()


variants = [v for v in dict.fromkeys(":".join([args.all, args.matched, args.seeds.replace(",", ":")]).split(":")) if v]
ref_m, ref_o, ref_r = macros(args.ref), overall(args.ref), per_run(args.ref)

# 1. printed numbers
print("1. Printed numbers of chapter 12 that move (value moved / printed text moved), of", len(ref_m))
for v in variants:
    m = macros(v)
    moved = {k for k in ref_m if m[k]["value"] != ref_m[k]["value"]}
    text = {k for k in moved if m[k]["text"] != ref_m[k]["text"]}
    kinds = {"smaa": lambda k: bool(SMAA.search(k)), "bayesLife": lambda k: bool(BL.search(k)) and not SMAA.search(k),
             "other": lambda k: not SMAA.search(k) and not BL.search(k)}
    print(f"   {v:10s} " + "; ".join(f"{n} {sum(map(f, moved))}/{sum(map(f, text))}" for n, f in kinds.items()))

# 2. overall comparisons
print("\n2. Overall comparisons (", len(ref_o), "): largest change of a share of first places (points) and of a mean rank")
rows = []
for v in variants:
    o = overall(v)
    df = max(abs(o[k]["first"][e] - ref_o[k]["first"][e]) for k in ref_o for e in ref_o[k]["first"])
    dr = max(abs(o[k]["mean_rank"][e] - ref_o[k]["mean_rank"][e]) for k in ref_o for e in ref_o[k]["mean_rank"])
    tv = np.mean([0.5 * sum(abs(o[k]["first"][e] - ref_o[k]["first"][e]) for e in ref_o[k]["first"]) for k in ref_o])
    rows.append({"variant": v, "max_first_points": 100 * df, "max_mean_rank": dr, "mean_total_variation_points": 100 * tv})
    print(f"   {v:10s} {100 * df:6.2f} points  {dr:6.3f}   (mean total variation of the shares {100 * tv:.2f} points)")
head = next(k for k in ref_o if k.endswith("|primary|full") and k.startswith("OVERALL|")) if any(
    k.startswith("OVERALL|") and k.endswith("|primary|full") for k in ref_o) else next(iter(ref_o))
print(f"   headline {head}: shares of first places (%)")
for e in ref_o[head]["first"]:
    print(f"     {e:32s} R {100 * ref_o[head]['first'][e]:6.2f}  " + "  ".join(
        f"{v} {100 * overall(v)[head]['first'][e]:6.2f}" for v in variants))

# 3. scaled losses of the bayesLife entries
print("\n3. Scaled losses of the bayesLife entries (each measure over the naive's), all overall comparisons:")
for v in variants:
    o = overall(v)
    d = [abs(o[k]["scaled"][e][c] - ref_o[k]["scaled"][e][c]) for k in ref_o if "scaled" in ref_o[k]
         for e in ref_o[k]["scaled"] if "bayesLife" in e for c in ref_o[k]["scaled"][e]]
    print(f"   {v:10s} cells {len(d)}, mean |change| {np.mean(d):.5f}, largest {np.max(d):.5f}")

# 4. per run
runs = [r for r in args.runs.split(",") if r]
pr = {v: per_run(v) for v in variants}
out_rows = []
if args.all:
    lx, rs = args.all.split(":")
    sel = [r for r in args.all_runs.split(",") if r] or list(ref_r.index)
    ref_a, pr_a = ref_r.loc[sel], {v: x.loc[sel] for v, x in pr.items()}
    print("\n4a. Every run lifex replaced (", len(sel), "): each measure's run mean; mean |change| and mean change "
          "(t over runs)")
    print(f"   {'measure':18s} {'lifex':>9s} {'R same':>9s} {'lifex mean':>11s} {'t':>6s} {'R same mean':>12s} {'t':>6s}")
    for m in ref_a.columns:
        a, b = (pr_a[lx][m] - ref_a[m]), (pr_a[rs][m] - ref_a[m])
        ta = a.mean() / (a.std(ddof=1) / np.sqrt(len(a))) if len(a) > 1 and a.std() > 0 else np.nan
        tb = b.mean() / (b.std(ddof=1) / np.sqrt(len(b))) if len(b) > 1 and b.std() > 0 else np.nan
        print(f"   {m:18s} {a.abs().mean():9.5f} {b.abs().mean():9.5f} {a.mean():11.5f} {ta:6.2f} {b.mean():12.5f} {tb:6.2f}")
        out_rows.append({"part": "all", "measure": m, "lifex_mean_abs": a.abs().mean(), "rsame_mean_abs": b.abs().mean(),
                         "lifex_mean": a.mean(), "lifex_t": ta, "rsame_mean": b.mean(), "rsame_t": tb})
if args.matched and runs:
    names = args.matched.split(":")
    lx, rr = names[0], names[1]
    rs = names[2] if len(names) > 2 else None
    print(f"\n4b. The {len(runs)} jobs R reran: each measure's run mean, mean |change| over the jobs")
    hdr = ["lifex", "R rerun"] + (["R same"] if rs else [])
    print(f"   {'measure':18s} " + " ".join(f"{h:>9s}" for h in hdr) + "   R's value")
    for m in ref_r.columns:
        vals = [(pr[v].loc[runs, m] - ref_r.loc[runs, m]).abs().mean() for v in [lx, rr] + ([rs] if rs else [])]
        print(f"   {m:18s} " + " ".join(f"{x:9.5f}" for x in vals) + f"   {ref_r.loc[runs, m].mean():.4f}")
        out_rows.append({"part": "matched", "measure": m, **dict(zip(hdr, vals, strict=True))})

    def job_stat(v):
        """Per job: the mean over measures of |change| / R's value (a relative change)."""
        return ((pr[v].loc[runs] - ref_r.loc[runs]).abs() / ref_r.loc[runs].abs()).mean(axis=1)

    sl, sr = job_stat(lx), job_stat(rr)
    print("\n   Job-level relative change (mean over measures of |change| / R's value), per job:")
    for j in runs:
        extra = f"  R same {job_stat(rs)[j]:.5f}" if rs else ""
        print(f"     {j:10s} lifex {sl[j]:.5f}  R rerun {sr[j]:.5f}{extra}")
    print(f"     mean        lifex {sl.mean():.5f}  R rerun {sr.mean():.5f}" + (f"  R same {job_stat(rs).mean():.5f}" if rs else ""))
    d = (sl - sr).to_numpy()
    if len(d) <= 16:
        flips = np.array(list(itertools.product([1, -1], repeat=len(d))))
        null = (flips * d).mean(axis=1)
        p = float((null >= d.mean() - 1e-15).mean())
        print(f"   lifex larger than R's rerun in {int((d > 0).sum())} of {len(d)} jobs; mean difference {d.mean():+.5f}; "
              f"one-sided sign-flip permutation p = {p:.3f} (H1: lifex differs from R more than R's rerun does)")
    if args.seeds:
        seeds = args.seeds.split(",")
        S = pd.DataFrame({v: job_stat(v) for v in seeds})
        print(f"\n   lifex with {len(seeds)} seeds beside R's rerun, per job (exchangeable if lifex is R):")
        for j in runs:
            rank = 1 + int((S.loc[j] < sr[j]).sum())
            print(f"     {j:10s} lifex {' '.join(f'{x:.5f}' for x in S.loc[j])}  R rerun {sr[j]:.5f} (rank {rank} of {len(seeds) + 1})")
        allv = np.column_stack([S.to_numpy(), sr.to_numpy()])          # (jobs, seeds + 1), the rerun last
        t_obs = (allv[:, :-1].mean(axis=1) - allv[:, -1]).sum()
        rng = np.random.default_rng(20261205)
        n = 200_000
        pick = rng.integers(0, allv.shape[1], size=(n, allv.shape[0]))
        tot = allv.sum(axis=1)
        k = allv.shape[1] - 1
        chosen = allv[np.arange(allv.shape[0]), pick]
        t_null = ((tot - chosen) / k - chosen).sum(axis=1)
        p = float((t_null >= t_obs - 1e-15).mean())
        print(f"   mean over jobs: lifex {S.to_numpy().mean():.5f} (seeds {', '.join(f'{x:.5f}' for x in S.mean())}), "
              f"R rerun {sr.mean():.5f}; permutation p = {p:.3f} (the rerun exchanged with each lifex run within its job)")
if args.out:
    Path(args.out).mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(Path(args.out) / "overall_changes.csv", index=False)
    pd.DataFrame(out_rows).to_csv(Path(args.out) / "per_run_changes.csv", index=False)
