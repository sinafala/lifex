"""MDMx's chapter 12 (the forecast evaluation) run with another engine's bayesLife forecasts, read only.

Runs every Python cell of one book's chapter 12 in order, as a render does, but:

* nothing is written to the book: ``mdmx.artifacts.stage`` is replaced by a read-only version that loads a
  stored artefact when its cache key is the reference run's and otherwise computes the step in memory, and only
  for the steps named by ``--recompute`` (bayesLife's MortCast schedules); ``save``, ``register_file`` and
  ``delete`` raise; ``latex.write_numbers``, ``latex.save_table``, ``plotting.save_figure`` and the provenance
  records do nothing;
* with ``--sub``, the forecasts (``forecasts.csv``) of the named bayesLife runs of the book's main batch replace
  R's stored ones after ``mdmx.bayeslife.offsite_runs`` has read and checked R's run; everything downstream (the
  MortCast schedules, the points, the intervals, the measures, the overall comparison) is MDMx's own code.

Writes to ``--out``: ``macros.json`` (every number the chapter reports, as ``latex.report`` records it),
``stages.json`` (each step: loaded, or computed and why), ``keys.json`` (each step's cache key, from the reference
run), ``frames/`` (the per-point values of the bayesLife entries and the naive, as Parquet), ``overall.json``
(every overall comparison's shares, mean ranks and scaled losses) and ``status.json``.

Usage, from the book's checkout with its Python (MDMX_SCRATCH outside the book: R's work folders go there):

    MDMX_PROJECT=companion MDMX_SCRATCH=<out>/scratch .venv/bin/python <lifex>/bench/ch12_scores.py \\
        --chapter companion/analysis/12-evaluation.qmd --out <out>/reference --mode reference
    ... --mode variant --ref <out>/reference --sub '<dir>/{run}/native/forecasts.csv' --runs all --out <out>/lifex

``--runs``: ``all`` (every run of the batch must have a file), ``auto`` (the runs that have one) or a
comma-separated list of run tags (``full-2015``).  A substituted file must have R's rows (country, sex, year).
"""

import argparse
import json
import linecache
import re
import sys
import threading
import time
import traceback
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from mdmx import artifacts, latex, paths, plotting, provenance
from mdmx import bayeslife as bl

ap = argparse.ArgumentParser()
ap.add_argument("--chapter", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--mode", choices=["reference", "variant"], required=True)
ap.add_argument("--ref", help="the reference run's output folder (variant mode)")
ap.add_argument("--sub", help="template of the substituted forecasts.csv, with {run}")
ap.add_argument("--runs", default="all")
ap.add_argument("--recompute", default="blsched",
                help="regular expression: steps that may be computed in memory when their key differs")
ap.add_argument("--verify-recompute", action="store_true",
                help="reference mode: also compute the --recompute steps and compare them with the stored ones")
args = ap.parse_args()

OUT = Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "frames").mkdir(exist_ok=True)
RECOMPUTE = re.compile(args.recompute)
LOCK = threading.Lock()
STAGES: list[dict] = []
KEYS: dict[str, list[dict]] = {}
OVERRIDE: dict[str, object] = {}
OVERRIDE_HASH: dict[str, str] = {}
REF_KEYS = json.loads((Path(args.ref) / "keys.json").read_text(encoding="utf-8")) if args.mode == "variant" else {}
VERIFY: dict[str, dict] = {}
SUBSTITUTED: dict[str, dict] = {}


# ── nothing is written to the book ───────────────────────────────────────────────────────────────

def _refuse(*a, **k):
    raise RuntimeError("ch12_scores: a write to the artefact store was attempted")


_orig_load = artifacts.load


def ro_load(name, *, quiet=False):
    if name in OVERRIDE:
        return OVERRIDE[name]
    return _orig_load(name, quiet=True)


def _key(name, inputs, params, code_key):
    ins = {i: OVERRIDE_HASH.get(i) or artifacts.meta(i)["content_hash"] for i in inputs}
    return {"inputs": ins, "params_hash": artifacts._hash_json(params), "code_hash": code_key[0],
            "uv_lock_sha256": provenance.lock_sha256()}


def _compare(stored, fresh):
    """Largest difference between two artefacts' arrays and frames (None where they cannot be compared)."""
    if artifacts.content_hash(stored) == artifacts.content_hash(fresh):
        return {"identical": True}
    out = {"identical": False}
    if isinstance(stored, dict) and isinstance(fresh, dict) and "schedules" in stored:
        a, b = np.asarray(stored["schedules"]), np.asarray(fresh["schedules"])
        out["schedules_shape_equal"] = a.shape == b.shape
        if a.shape == b.shape:
            out["schedules_max_abs"] = float(np.nanmax(np.abs(a - b)))
        out["rounds"] = (stored.get("rounds"), fresh.get("rounds"))
    return out


def ro_stage(name, compute, *, inputs=(), params=None, code=None, desc="", force=False):
    inputs = list(inputs)
    code = [compute] if code is None else list(code)
    code_key = artifacts._code_hash(code)
    key = _key(name, inputs, params, code_key)
    t0 = time.perf_counter()
    rec = {"name": name}
    if not artifacts.exists(name):
        raise RuntimeError(f"ch12_scores: artefact {name} is not in the store")
    old = artifacts.meta(name)
    stored_ok = (old.get("inputs") == key["inputs"] and old.get("params_hash") == key["params_hash"]
                 and old.get("code_hash") == key["code_hash"] and old.get("uv_lock_sha256") == key["uv_lock_sha256"])
    if args.mode == "reference":
        with LOCK:
            KEYS.setdefault(name, []).append(key)
        rec["action"] = "loaded" if stored_ok else "loaded (stored key differs)"
        if not stored_ok:
            rec["differs"] = [k for k in ("inputs", "params_hash", "code_hash", "uv_lock_sha256")
                              if old.get(k) != key[k]]
            # A step whose code calls artifacts.load or .stage hashes this script's replacements in a render's place.
            rec["harness_in_key"] = [n for n in code_key[1] if n.split(".")[0] == "__main__"
                                     and n.split(".")[-1] in HARNESS_NAMES]
            rec["stored_code"], rec["code_now"] = old.get("code"), code_key[1]
        result = _orig_load(name, quiet=True)
        if args.verify_recompute and RECOMPUTE.search(name):
            fresh = compute()
            with LOCK:
                VERIFY[name] = _compare(result, fresh)
            rec["action"] += "; recomputed to verify"
    else:
        if key in REF_KEYS.get(name, []):
            rec["action"] = "loaded"
            result = _orig_load(name, quiet=True)
        elif RECOMPUTE.search(name):
            result = compute()
            h = artifacts.content_hash(result)
            with LOCK:
                OVERRIDE[name], OVERRIDE_HASH[name] = result, h
            rec["action"] = "computed in memory"
            ref = REF_KEYS.get(name, [{}])[0]
            rec["differs"] = [k for k in key if ref.get(k) != key[k]]
        else:
            ref = REF_KEYS.get(name, [{}])[0]
            raise RuntimeError(f"ch12_scores: step {name}'s key differs from the reference run's "
                               f"({[k for k in key if ref.get(k) != key[k]]}) and it may not be recomputed")
    rec["seconds"] = round(time.perf_counter() - t0, 2)
    with LOCK:
        STAGES.append(rec)
    return result


HARNESS_NAMES = {"ro_stage", "ro_load", "_key", "_compare", "_refuse", "_no_figure", "_start", "sub_offsite"}
artifacts.stage = ro_stage
artifacts.load = ro_load
artifacts.save = artifacts._write = artifacts.register_file = artifacts.delete = _refuse
latex.write_numbers = lambda *a, **k: None
latex.save_table = lambda *a, **k: None


def _no_figure(fig, *a, **k):
    plt.close(fig)


plotting.save_figure = _no_figure
provenance.record_output = lambda *a, **k: None
provenance.end_chapter = lambda *a, **k: None


def _start(name, *a, **k):
    provenance._STATE.update(chapter=name, inputs={}, started=provenance.now(), outputs=[], cells={})


provenance.start_chapter = _start


# ── the substitution ─────────────────────────────────────────────────────────────────────────────

BOOK_BL = (paths.bayeslife() / "chapter-12-input").resolve()
_orig_offsite = bl.offsite_runs
KEYCOLS = ["country_code", "sex", "year"]


def sub_offsite(folder, *a, **k):
    out = _orig_offsite(folder, *a, **k)
    if args.mode != "variant" or not args.sub or Path(folder).resolve() != BOOK_BL:
        return out
    tags = {f"{p}-{o}": (p, o) for p, o in out}
    if args.runs == "all":
        wanted = sorted(tags)
    elif args.runs == "auto":
        wanted = sorted(t for t in tags if Path(args.sub.format(run=t)).is_file())
    else:
        wanted = args.runs.split(",")
    missing = [t for t in wanted if t not in tags or not Path(args.sub.format(run=t)).is_file()]
    if missing or not wanted:
        raise RuntimeError(f"ch12_scores: no substituted forecasts for {missing or 'any run'}")
    new = dict(out)
    for t in wanted:
        run = dict(out[tags[t]])
        theirs = pd.read_csv(args.sub.format(run=t), encoding="utf-8")
        mine = run["forecasts"]
        if list(theirs.columns) != list(mine.columns):
            raise RuntimeError(f"ch12_scores: {t}: columns {list(theirs.columns)} are not R's {list(mine.columns)}")
        a = mine.sort_values(KEYCOLS).reset_index(drop=True)
        b = theirs.sort_values(KEYCOLS).reset_index(drop=True)
        if not a[KEYCOLS].equals(b[KEYCOLS]):
            raise RuntimeError(f"ch12_scores: {t}: the substituted rows are not R's (country, sex, year)")
        num = [c for c in mine.columns if c not in KEYCOLS]
        d = (b[num] - a[num]).abs()
        SUBSTITUTED[t] = {"file": args.sub.format(run=t), "rows": len(b), "mean_abs_diff_median": float(d["median"].mean()),
                          "max_abs_diff": float(d.to_numpy().max())}
        run["forecasts"] = theirs
        new[tags[t]] = run
    return new


bl.offsite_runs = sub_offsite


# ── the chapter's cells ──────────────────────────────────────────────────────────────────────────

def cells(path):
    text = Path(path).read_text(encoding="utf-8")
    return [m.group(1) for m in re.finditer(r"^```\{python\}[^\n]*\n(.*?)^```\s*$", text, flags=re.DOTALL | re.MULTILINE)]


# Record checks that compare a reading typed into the config when a look at held-out data was made with the
# chapter's value now (the US book's [usa.looks] check, to four decimals): any other bayesLife forecast moves
# them, R's own rerun included, so a variant records the message instead of stopping.
GUARDS = [('raise ValueError(f"look {look_}\'s recorded reading no longer holds: {bad}")',
           '_ch12_guard(f"look {look_}\'s recorded reading no longer holds: {bad}")')]
GUARD_MESSAGES: list[str] = []
NS = {"__name__": "__main__", "_ch12_guard": GUARD_MESSAGES.append}
status = {"mode": args.mode, "chapter": args.chapter, "project": paths.project(), "root": str(paths.root()),
          "sub": args.sub, "runs": args.runs, "started": time.strftime("%Y-%m-%d %H:%M:%S")}
t_start = time.perf_counter()
CELLS = cells(args.chapter)
done = 0
try:
    for i, src in enumerate(CELLS):
        if args.mode == "variant":
            for old, new in GUARDS:
                src = src.replace(old, new)
        fname = f"<ch12-cell-{i}>"
        linecache.cache[fname] = (len(src), None, src.splitlines(True), fname)
        exec(compile(src, fname, "exec"), NS)  # noqa: S102 (running the chapter's cells is the point)
        plt.close("all")
        done = i + 1
    status["ok"] = True
except Exception:  # noqa: BLE001 (a failed cell is recorded in status.json and the run exits 1)
    status["ok"] = False
    status["error"] = traceback.format_exc()
status.update(cells=len(CELLS), cells_run=done, seconds=round(time.perf_counter() - t_start, 1),
              substituted=SUBSTITUTED, verify=VERIFY, guards=GUARD_MESSAGES)


# ── outputs ──────────────────────────────────────────────────────────────────────────────────────

def _jsonable(v):
    if isinstance(v, (np.generic,)):
        return v.item()
    if isinstance(v, float) and not np.isfinite(v):
        return str(v)
    return v


macros = {k: {"value": _jsonable(r["value"]), "text": r["text"]} for k, r in latex.reported().items()}
(OUT / "macros.json").write_text(json.dumps(macros, indent=1, default=str), encoding="utf-8")
(OUT / "stages.json").write_text(json.dumps(STAGES, indent=1), encoding="utf-8")
if args.mode == "reference":
    (OUT / "keys.json").write_text(json.dumps(KEYS, indent=1), encoding="utf-8")


def _bl_rows(df, col):
    keep = df[col].astype(str).str.contains("bayesLife") | (df[col] == "Naive")
    return df[keep]


for name in ("VALS", "VALS_OWN", "errs"):
    df = NS.get(name)
    if isinstance(df, pd.DataFrame):
        col = "method" if "method" in df.columns else "entry"
        _bl_rows(df, col).reset_index(drop=True).to_parquet(OUT / "frames" / f"{name}.parquet")
for name in ("quant", "Q_RULE"):
    q = NS.get(name)
    if isinstance(q, dict):
        for label, df in q.items():
            if "bayesLife" in str(label) and isinstance(df, pd.DataFrame):
                tag = re.sub(r"[^A-Za-z0-9]+", "_", str(label)).strip("_")
                df.to_parquet(OUT / "frames" / f"{name}-{tag}.parquet")

overall = {}
for name, obj in NS.items():
    if name.startswith("OVERALL") and isinstance(obj, dict):
        for k, r in obj.items():
            if isinstance(r, dict) and "first" in r:
                rec = {"first": {str(m): float(v) for m, v in r["first"].items()},
                       "mean_rank": {str(m): float(v) for m, v in r["mean_rank"].items()}}
                if isinstance(r.get("scaled"), pd.DataFrame):
                    rec["scaled"] = json.loads(r["scaled"].to_json(orient="index"))
                if isinstance(r.get("losses"), pd.DataFrame):
                    rec["losses"] = json.loads(r["losses"].to_json(orient="index"))
                overall[f"{name}|{'|'.join(map(str, k)) if isinstance(k, tuple) else k}"] = rec
(OUT / "overall.json").write_text(json.dumps(overall, indent=1), encoding="utf-8")
(OUT / "status.json").write_text(json.dumps(status, indent=1, default=str), encoding="utf-8")
print(f"{'ok' if status['ok'] else 'FAILED'}: {done}/{len(CELLS)} cells, {len(macros)} macros, "
      f"{status['seconds']} s; steps computed in memory: {sum(1 for s in STAGES if 'computed' in s['action'])}")
if not status["ok"]:
    print(status["error"])
    sys.exit(1)
