#!/usr/bin/env python3
"""Validation of DSEP4 Monte Carlo runs of one ying8 cluster (d4mc), used by the lit_fits campaign driver before and
after a cluster's full build. For every run that has an isochrone file it checks:
  masses   status.txt has 39 masses (the M15 mass list; --nmass for other lists)
  mc       at least one mass log prints DSEP's Monte Carlo line "triple-alpha luminosity reached 1% of total"
           (the user's rule: with Monte Carlo on, DSEP prints it at the RGB tip)
  var      the logs echo this run's var file and its [Fe/H] / [a/Fe] / Yp / mixing length (run_d4_one.sh lines), equal
           to the file's values
  ages     isochrones_example.txt has 91 age blocks (8-17 Gyr)
    d4check.py CL_DIR VARDIR FEH [--min N] [--write-runs FILE] [--sample N]
CL_DIR holds tracks/, iso/, logs/. Exit 0 if at least N runs (default 5) were checked and >= 90 % pass every check;
--write-runs writes the passing runs (one per line). Prints a summary and the first failures."""
import argparse
import glob
import os
import re
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("cl_dir"); ap.add_argument("vardir"); ap.add_argument("feh")
ap.add_argument("--min", type=int, default=5); ap.add_argument("--write-runs")
ap.add_argument("--sample", type=int, default=0, help="check only the first N runs")
ap.add_argument("--nmass", type=int, default=39, help="masses expected per run (39; the fine-mass test: 52)")
a = ap.parse_args()
sign, intfeh = a.feh[0], a.feh[1:].replace(".", "")
MC = "triple-alpha luminosity reached 1% of total"
runs = sorted(int(os.path.basename(os.path.dirname(os.path.dirname(f))))
              for f in glob.glob(f"{a.cl_dir}/iso/*/isos/isochrones_example.txt"))
if a.sample:
    runs = runs[:a.sample]
ok, bad = [], []
for r in runs:
    why = []
    st = f"{a.cl_dir}/tracks/{r}/status.txt"
    nm = len({l.split()[0] for l in open(st)}) if os.path.exists(st) else 0
    if nm < a.nmass:
        why.append(f"masses {nm}/{a.nmass}")
    logs = sorted(glob.glob(f"{a.cl_dir}/logs/mass/{r}.*.log"))
    if not any(MC in open(f, errors="ignore").read() for f in logs):
        why.append("no Monte Carlo line")
    vf = f"{a.vardir}/varfeh{sign}{intfeh}.{r}"
    v = [float(l.split()[0]) for l in open(vf) if l.strip()]
    txt = open(logs[0], errors="ignore").read() if logs else ""
    got = {k: re.search(rf"{re.escape(k)} = (\S+)", txt) for k in ("[Fe/H]", "[a/Fe]", "Yp", "mixL")}
    want = {"[Fe/H]": v[0], "[a/Fe]": v[2], "Yp": v[1], "mixL": v[3]}
    if vf not in txt or any(got[k] is None or abs(float(got[k].group(1)) - want[k]) > 1e-5 for k in want):
        why.append("var file not echoed / values differ")
    try:
        ages = np.loadtxt(f"{a.cl_dir}/iso/{r}/isos/isochrones_example.txt", comments="#", usecols=1)
        na = len(np.unique(np.round(ages / 1e9, 1)))
    except Exception:
        na = 0
    if na != 91:
        why.append(f"ages {na}/91")
    (bad if why else ok).append((r, why))
n = len(runs)
frac = len(ok) / n if n else 0.0
print(f"{a.cl_dir}: {n} runs with isochrones; pass {len(ok)} ({frac:.1%}); fail {len(bad)}")
for r, why in bad[:15]:
    print(f"  {r}: {'; '.join(why)}")
if a.write_runs:
    open(a.write_runs, "w").write("".join(f"{r}\n" for r, _ in ok))
sys.exit(0 if n >= a.min and frac >= 0.9 else 1)
