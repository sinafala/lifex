"""Rebuild the MortCast inputs of MDMx's bayesLife runs, for the parity of `lifex mortcast` with R.

For every bayesLife run of a book's chapter 12 (policy x origin), writes the work folder that
`mdmx.bayeslife.schedules` gives `R/mortcast_schedules.R` in its **first** call: `rates.csv` (the
comparators' smoothed rates over each population's fitting window), `e0.csv` (bayesLife's
median female and male e0 after the origin) and `settings.json` (`{"rotate": true}`).

It reads MDMx's artefact store only through `mdmx.artifacts.load` (never `stage` or `save`) and
rebuilds the jobs as `mdmx.evaluation.context` does; each run's jobs and forecasts are checked
against the content hashes recorded by the stored schedules (`evaluation_blsched_*`), and the
targets against their `e0_check`.  The data come from the Human Mortality Database (or WPP):
run it locally, with the output folder **outside the lifex repository**.

Numbers are written with 15 significant digits, so that R and lifex read the same doubles (R's
parser is inexact beyond 15 digits on Apple Silicon); MDMx's own call writes 17, so these inputs
can differ from the production ones in the 16th digit, which does not matter for parity.

Run with MDMx's Python, from MDMx's root, with MDMX_PROJECT (companion or companion-wpp) and
MDMX_SCRATCH (a folder for any scratch file) set:

    MDMX_PROJECT=companion MDMX_SCRATCH=<MDMx>/work/lifex/mortcast/scratch \\
        <MDMx>/.venv/bin/python <lifex>/bench/mortcast_inputs.py --out <MDMx>/work/lifex/mortcast/hmd
    (options: --runs full-2015,win-1950 to choose runs; --section wpp for the WPP book)
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from mdmx import artifacts
from mdmx import bayeslife as bl
from mdmx import forecast as fc
from mdmx.config import params
from mdmx.evaluation import Design


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--runs", default="", help="comma-separated policy-origin, e.g. full-2015 (default: all)")
    ap.add_argument("--section", default="hmd", choices=["hmd", "wpp"],
                    help="parameter sections: the HMD companion's or the WPP book's (mdmx.wpp.section)")
    a = ap.parse_args()
    if a.section == "wpp":
        from mdmx import wpp
        section = wpp.section
    else:
        section = params().section
    E = section("evaluation")
    design = Design.from_params(E)
    T = artifacts.load("tensor", quiet=True)
    pops, years = np.asarray(T["pops"]), np.asarray(T["years"]).astype(int)
    jobs = fc.cv_jobs(T["observed"], pops, years, list(design.origins), design.horizon, design.min_train_years,
                      design.min_test_years)
    jobs = {"full": jobs, "win": fc.restrict_fit_window(jobs, design.window)}
    smoothed = artifacts.load("forecast_cmp_smoothed", quiet=True)["smoothed"]
    wanted = {r for r in a.runs.split(",") if r}
    done = []
    for policy in ("full", "win"):
        for origin in design.origins:
            tag = f"{policy}-{origin}"
            if wanted and tag not in wanted:
                continue
            name = f"evaluation_bl_{policy}_{origin}"
            try:
                result = artifacts.load(name, quiet=True)
            except FileNotFoundError:
                print(f"{tag}: no artefact {name}, skipped", file=sys.stderr)
                continue
            jp = jobs[policy]
            jo = jp[jp["origin"] == origin].reset_index(drop=True)
            # the hashes the stored schedules were keyed on
            sched_meta = artifacts.meta(f"evaluation_blsched_{policy}_{origin}")
            if sched_meta["params"]["jobs"] != artifacts.content_hash(jo):
                raise SystemExit(f"{tag}: the rebuilt jobs differ from those of the stored schedules")
            if sched_meta["params"]["forecasts"] != artifacts.content_hash(result["forecasts"]):
                raise SystemExit(f"{tag}: the forecasts differ from those of the stored schedules")
            # as mdmx.bayeslife.schedules builds its first call
            pts = bl.points(result, origin)["points"]
            pts = pts[(pts["year"] > origin) & pts["sex"].isin(["female", "male"])]
            med = pts.pivot_table(index=["pop", "year"], columns="sex", values="e0_fc").reset_index()
            med = med[["pop", "year", "female", "male"]]
            win = jo[["pop", "first_year", "last_train_year"]]
            rates = smoothed.merge(win, on="pop", how="inner")
            rates = rates[(rates["year"] >= rates["first_year"]) & (rates["year"] <= rates["last_train_year"])]
            missing = sorted(set(med["pop"]) - set(rates["pop"]))
            if missing:
                raise SystemExit(f"{tag}: no smoothed rates for {missing}")
            rates = rates[["pop", "sex", "year", "age", "mx"]]
            # the targets against the stored check's medians
            chk = artifacts.load(f"evaluation_blsched_{policy}_{origin}", quiet=True)["e0_check"]
            m = med.merge(chk[["pop", "year", "female_bl", "male_bl"]], on=["pop", "year"], how="inner",
                          validate="one_to_one")
            if len(m) != len(med) or not (np.array_equal(m["female"], m["female_bl"])
                                          and np.array_equal(m["male"], m["male_bl"])):
                raise SystemExit(f"{tag}: the medians differ from the stored schedules' check")
            folder = a.out / tag
            folder.mkdir(parents=True, exist_ok=True)
            rates.to_csv(folder / "rates.csv", index=False, lineterminator="\n", float_format="%.15g")
            med.to_csv(folder / "e0.csv", index=False, lineterminator="\n", float_format="%.15g")
            (folder / "settings.json").write_text(json.dumps({"rotate": True}, indent=1), encoding="utf-8")
            done.append({"run": tag, "pops": med["pop"].nunique(), "years": med["year"].nunique(),
                         "rate_rows": len(rates), "rounds": int(artifacts.load(
                             f"evaluation_blsched_{policy}_{origin}", quiet=True)["rounds"])})
            print(f"{tag}: {done[-1]['pops']} populations, {done[-1]['years']} years", file=sys.stderr)
    pd.DataFrame(done).to_csv(a.out / "runs.csv", index=False, lineterminator="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
