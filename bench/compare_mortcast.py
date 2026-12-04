"""Compares `lifex mortcast`'s mx.csv with R's in every run folder (bench/mortcast_parity_all.sh).

    python3 bench/compare_mortcast.py <folder of run folders>

Writes <folder>/mortcast_parity.csv: per run and sex, the number of rates, how many are
bit-identical as read from the two files, the largest absolute and relative differences and the
number of rates differing by more than 1e-12 (relative), and how many of lifex's rates, rounded
to 15 significant digits, equal R's; and, where bench/r_mortcast_17.R has written R's values at
full precision (mx17.csv), how many are bit-identical to them.  R's fwrite writes 15 significant digits, so a difference up to about 5e-15
relative is R's rounding of its output.  Only numbers are written; the folders' data stay local.
"""

import csv
import sys
from pathlib import Path


def read(path):
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[(r["pop"], r["sex"], int(r["year"]), int(float(r["age"])))] = float(r["mx"])
    return out


def main(folder):
    rows = []
    for d in sorted(p for p in Path(folder).iterdir() if p.is_dir()):
        rf, lf = d / "mx.csv", d / "lifex" / "mx.csv"
        if not (rf.exists() and lf.exists()):
            rows.append({"run": d.name, "sex": "", "n": 0, "note": "missing output"})
            continue
        r, l = read(rf), read(lf)
        r17 = read(d / "mx17.csv") if (d / "mx17.csv").exists() else None
        if r17 is not None and set(r17) != set(l):
            r17 = None
        if set(r) != set(l):
            rows.append({"run": d.name, "sex": "", "n": 0,
                         "note": f"different cells: R {len(r)}, lifex {len(l)}, common {len(set(r) & set(l))}"})
            continue
        for sex in ("female", "male"):
            keys = [k for k in r if k[1] == sex]
            n = len(keys)
            same = sum(r[k] == l[k] for k in keys)
            # R's fwrite writes 15 significant digits: lifex's value rounded to 15 digits
            same15 = sum(float(f"{l[k]:.15g}") == r[k] for k in keys)
            # R's own values at 17 digits (bench/r_mortcast_17.R), when written
            same17 = sum(r17[k] == l[k] for k in keys) if r17 is not None else ""
            absd = [abs(l[k] - r[k]) for k in keys]
            reld = [abs(l[k] - r[k]) / abs(r[k]) if r[k] != 0 else abs(l[k]) for k in keys]
            rows.append({"run": d.name, "sex": sex, "n": n, "identical": same, "equal_at_15_digits": same15, "bit_identical_to_r17": same17,
                         "max_abs": f"{max(absd):.3e}", "max_rel": f"{max(reld):.3e}",
                         "n_rel_gt_1e-12": sum(x > 1e-12 for x in reld), "note": ""})
    cols = ["run", "sex", "n", "identical", "equal_at_15_digits", "bit_identical_to_r17", "max_abs", "max_rel", "n_rel_gt_1e-12", "note"]
    with open(Path(folder) / "mortcast_parity.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    ok = [x for x in rows if not x.get("note")]
    print(f"{len({x['run'] for x in rows})} runs; {sum(x['n'] for x in ok)} rates compared; "
          f"{sum(x['identical'] for x in ok)} identical as read, "
          f"{sum(x['equal_at_15_digits'] for x in ok)} equal to R's at R's 15 digits, "
          f"{sum(x['bit_identical_to_r17'] or 0 for x in ok)} bit-identical to R's full-precision values; "
          f"largest relative difference {max(float(x['max_rel']) for x in ok):.3e}; "
          f"rates beyond 1e-12: {sum(x['n_rel_gt_1e-12'] for x in ok)}; "
          f"problems: {[x['run'] + ': ' + x['note'] for x in rows if x.get('note')]}")


if __name__ == "__main__":
    main(sys.argv[1])
