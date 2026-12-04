"""Compares lifex's Raftery-Lewis result on R's chains (forecast-from-r's raftery.csv) with what
MDMx's R driver recorded at its last check (diagnostics.csv: the world rows of the last loop).

Usage: python3 -I bench/compare_raftery.py <R diagnostics.csv> <lifex raftery.csv> <run> <summary csv>
Appends one row to the summary and prints it.
"""

import csv
import os
import sys

r_file, l_file, run, summary = sys.argv[1:5]
with open(r_file, encoding="utf-8", newline="") as f:
    rows = [r for r in csv.DictReader(f) if r["kind"] == "world"]
last = max(int(float(r["loop"])) for r in rows)
r = [x for x in rows if int(float(x["loop"])) == last][0]
with open(l_file, encoding="utf-8", newline="") as f:
    lx = next(csv.DictReader(f))


def num(s):
    return None if s in ("", "NA") else float(s)


same_ok = r["raftery_ok"] == lx["raftery_ok"]
same_n = num(r["raftery_iter_needed"]) == num(lx["raftery_iter_needed"])
same_note = (r["note"] or "") == (lx["note"] or "")
new = not os.path.exists(summary)
with open(summary, "a", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    if new:
        w.writerow(["run", "r_ok", "lifex_ok", "r_iter_needed", "lifex_iter_needed", "r_note", "lifex_note", "identical"])
    w.writerow([run, r["raftery_ok"], lx["raftery_ok"], r["raftery_iter_needed"], lx["raftery_iter_needed"],
                r["note"], lx["note"], same_ok and same_n and same_note])
print(f"{run} Raftery-Lewis: R {r['raftery_ok']} {r['raftery_iter_needed']} '{r['note']}', "
      f"lifex {lx['raftery_ok']} {lx['raftery_iter_needed']} '{lx['note']}': "
      + ("identical" if same_ok and same_n and same_note else "DIFFERENT"))
