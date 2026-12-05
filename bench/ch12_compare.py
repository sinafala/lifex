"""Compares runs of bench/ch12_scores.py: the reference against the book's published numbers, and each variant
(another engine's bayesLife forecasts) against the reference.

Writes to --out (outside the repository; the values derive from the book's data):

* ``reference_vs_published.csv``: every chapter-12 macro, published and recomputed, and whether they agree;
* ``macros.csv``: for each variant, every macro whose value differs from the reference's, with the difference
  (``kind``: ``smaa`` for the overall comparisons' shares, mean ranks and places, ``bayeslife`` for a macro
  named after a bayesLife entry, ``other``);
* ``per_run.csv``: each bayesLife run's mean of every measure of the overall comparison over its scored
  points (``VALS``: the comparison's intervals by the rule; ``VALS_OWN``: the frozen design's, bayesLife's own
  intervals), for the reference and every variant;
* ``overall.csv``: every overall comparison's share of first places and mean rank, by entry, reference and
  variants;

and prints a summary.

Usage: python ch12_compare.py --published <book>/results/numbers.json --ref <dir> --variant <name>=<dir> ...
       --out <dir>
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--published", required=True)
ap.add_argument("--chapter", default="12-evaluation")
ap.add_argument("--ref", required=True)
ap.add_argument("--variant", action="append", default=[])
ap.add_argument("--out", required=True)
args = ap.parse_args()
OUT = Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)

SMAA = re.compile(r"^ev(Wpp|Usa)?(First|Rank|Place)")
BL = re.compile(r"Bl(All|Win|[A-Z]|$)")
# Run times and the machine: they differ between any two runs of the same code.
TIMING = re.compile(r"(Seconds|Minutes|Hours|Runtime|RunTime|Machine|Time[A-Z]|Time$|Speed)")


def load_macros(folder):
    return json.loads((Path(folder) / "macros.json").read_text(encoding="utf-8"))


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x


pub = {k: v for k, v in json.loads(Path(args.published).read_text(encoding="utf-8")).items()
       if v.get("chapter") == args.chapter}
ref = load_macros(args.ref)
rows = []
for k in sorted(set(pub) | set(ref)):
    p, r = pub.get(k), ref.get(k)
    pv, rv = (num(p["value"]) if p else None), (num(r["value"]) if r else None)
    same_text = bool(p and r and p["text"] == r["text"])
    same_value = bool(p and r and (p["value"] == r["value"] or (pv is not None and rv is not None and
                                                                (pv == rv or (np.isnan(pv) and np.isnan(rv))))))
    rows.append({"macro": k, "published": None if p is None else p["value"], "recomputed": None if r is None else r["value"],
                 "published_text": None if p is None else p["text"], "recomputed_text": None if r is None else r["text"],
                 "same_text": same_text, "same_value": same_value, "timing": bool(TIMING.search(k))})
rvp = pd.DataFrame(rows)
rvp.to_csv(OUT / "reference_vs_published.csv", index=False)
both = rvp[rvp["published"].notna() & rvp["recomputed"].notna()]
print(f"Reference against the published chapter: {len(pub)} published macros, {len(ref)} recomputed, "
      f"{len(both)} in both; equal values {int(both['same_value'].sum())}, equal text {int(both['same_text'].sum())}; "
      f"only published {int(rvp['recomputed'].isna().sum())}, only recomputed {int(rvp['published'].isna().sum())}")
bad = both[~both["same_value"]]
print(f"  values that differ: {len(bad)} ({int(bad['timing'].sum())} run times or machines)")
for r_ in bad[~bad["timing"]].head(30).itertuples():
    print(f"    {r_.macro}: published {r_.published_text!r}, recomputed {r_.recomputed_text!r}")

variants = dict(v.split("=", 1) for v in args.variant)
mrows = []
for name, folder in variants.items():
    var = load_macros(folder)
    st = json.loads((Path(folder) / "status.json").read_text(encoding="utf-8"))
    print(f"\n{name}: {'ok' if st['ok'] else 'FAILED'}; {len(st.get('substituted', {}))} runs substituted; "
          f"{len(var)} macros")
    for k in sorted(set(ref) | set(var)):
        a, b = ref.get(k), var.get(k)
        if a is not None and b is not None and a["value"] == b["value"]:
            continue
        av, bv = (num(a["value"]) if a else None), (num(b["value"]) if b else None)
        kind = "smaa" if SMAA.search(k) else "bayeslife" if BL.search(k) else "timing" if TIMING.search(k) else "other"
        mrows.append({"variant": name, "macro": k, "kind": kind, "ref": None if a is None else a["value"],
                      "var": None if b is None else b["value"], "ref_text": None if a is None else a["text"],
                      "var_text": None if b is None else b["text"],
                      "diff": (bv - av) if av is not None and bv is not None else None,
                      "text_differs": (a or {}).get("text") != (b or {}).get("text")})
md = pd.DataFrame(mrows)
md.to_csv(OUT / "macros.csv", index=False)
if len(md):
    print("\nMacros whose value moved from the reference, by variant and kind (text: the printed value moved):")
    print(md.groupby(["variant", "kind"]).agg(moved=("macro", "size"), text_moved=("text_differs", "sum"))
          .to_string())

# Per run: each measure's mean over the run's scored points.
MEAS = ["mae:female", "mae:male", "mae:gap", "rmse:sexdiff_dx", "rmse:schedule_dx", "mae:e65female",
        "mae:e65male", "wis:female", "wis:male", "mae:both", "absbias:both"]


def per_run(folder, frame):
    path = Path(folder) / "frames" / f"{frame}.parquet"
    if not path.is_file():
        return None
    v = pd.read_parquet(path)
    v = v[v["method"].astype(str).str.contains("bayesLife")]
    v = v.assign(policy=np.where(v["method"].astype(str).str.contains("50"), "win", "full"))
    cols = [c for c in MEAS if c in v.columns]
    g = v.groupby(["policy", "origin", "era"])[cols].mean()
    g["points"] = v.groupby(["policy", "origin", "era"]).size()
    return g.reset_index()


prow = []
for frame in ("VALS", "VALS_OWN"):
    for name, folder in {"reference": args.ref, **variants}.items():
        g = per_run(folder, frame)
        if g is not None:
            prow.append(g.assign(variant=name, frame=frame))
if prow:
    pr = pd.concat(prow, ignore_index=True)
    pr.to_csv(OUT / "per_run.csv", index=False)

orow = []
for name, folder in {"reference": args.ref, **variants}.items():
    path = Path(folder) / "overall.json"
    if not path.is_file():
        continue
    for key, r in json.loads(path.read_text(encoding="utf-8")).items():
        for m in r["first"]:
            orow.append({"variant": name, "comparison": key, "entry": m, "first": r["first"][m],
                         "mean_rank": r["mean_rank"][m]})
if orow:
    ov = pd.DataFrame(orow)
    ov.to_csv(OUT / "overall.csv", index=False)
    w = ov.pivot_table(index=["comparison", "entry"], columns="variant", values=["first", "mean_rank"])
    for name in variants:
        if ("first", name) in w:
            df = (w[("first", name)] - w[("first", "reference")]).abs()
            dr = (w[("mean_rank", name)] - w[("mean_rank", "reference")]).abs()
            print(f"{name}: overall comparisons {w.index.get_level_values(0).nunique()}; largest change of a share of "
                  f"first places {100 * df.max():.2f} points, of a mean rank {dr.max():.3f}")
