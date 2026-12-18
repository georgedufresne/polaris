#!/usr/bin/env python3
"""Inputs for tests 2 and 3 (user 2026-12-17: "let's try those 3"):
  test 2, M30_WYM "Ying-matched W": W v1.4 regenerated with Ying's Z (--z-factor 1.0) and alexcoef frozen at 1.0 (dead in
          his code; his published RGB matches DSEP4 at the var alexcoef, not at his alex.f 1.5 hack), conductive opacity
          at W's default (cond=zero, as production). 200 random shared sets with cocoef >= 1 (the half his fits use).
  test 3, M30_D4F "fine-mass real tracks": DSEP4 Monte Carlo ON, Ying's Z (Martin's gs98getz), alexcoef = opalcoef2 =
          cocoef = 1.0 (frozen as in his code / W), the 39 production masses + 0.66-0.82 Msun every 0.01. 60 sets: the 4
          cut-test sets, 28 of W's best old-mode sets, 28 of Ying's best sets (all shared, cocoef >= 1).
Var files: copies of emul_W14/gc_v7/m30_1000/var/varfeh-231.<run> with only those lines changed.
    make_sets.py -> var_wym/, var_d4f/, M30_WYM.runs, M30_D4F.runs (also copied to lit_fits/fits/)"""
import os, re, shutil
import numpy as np, pandas as pd
L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; HERE = os.path.dirname(os.path.abspath(__file__))
SRC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var"
shared = sorted(set(int(x) for x in open(f"{L}/fits/M30_WVC_refined/runs.txt").read().split())
                & set(int(x) for x in open(f"{L}/fits/M30_yingiso_refined/runs.txt").read().split()))


def val(run, key):
    for l in open(f"{SRC}/varfeh-231.{run}"):
        p = l.split(None, 1)
        if len(p) == 2 and p[1].strip() == key:
            return float(p[0])


hi = [r for r in shared if val(r, "cocoef") >= 1.0]
rng = np.random.default_rng(20261217)
wym = sorted(rng.choice(hi, 200, replace=False).tolist())
ww = pd.read_csv(f"{L}/fits/M30_WVC_refined/posterior_strict/posterior_weights.csv")
yy = pd.read_csv(f"{L}/fits/M30_yingiso_refined/posterior_strict/posterior_weights.csv")
w_old = ww[ww.age_gyr >= 14].groupby("simulation_id").P_KS_normalized.sum().sort_values(ascending=False).index
y_top = yy.groupby("simulation_id").P_KS_normalized.sum().sort_values(ascending=False).index
d4f = [20814, 20934, 21125, 20201]
for r in w_old:
    if len([x for x in d4f if x in w_old]) + 0 >= 0 and r in hi and r not in d4f and len(d4f) < 32:
        d4f.append(int(r))
for r in y_top:
    if r in hi and r not in d4f and len(d4f) < 60:
        d4f.append(int(r))
d4f = sorted(d4f)


def write(dirn, runs, changes):
    os.makedirs(f"{HERE}/{dirn}", exist_ok=True)
    for r in runs:
        out = []
        for l in open(f"{SRC}/varfeh-231.{r}"):
            p = l.split(None, 1)
            if len(p) == 2 and p[1].strip() in changes:
                l = f"{changes[p[1].strip()]:.6f}     {p[1]}"
            out.append(l)
        open(f"{HERE}/{dirn}/varfeh-231.{r}", "w").write("".join(out))


write("var_wym", wym, {"alexcoef": 1.0})
write("var_d4f", d4f, {"alexcoef": 1.0, "opalcoef2": 1.0, "cocoef": 1.0})
for name, runs in (("M30_WYM", wym), ("M30_D4F", d4f)):
    open(f"{HERE}/{name}.runs", "w").write("".join(f"{r}\n" for r in runs))
    shutil.copy(f"{HERE}/{name}.runs", f"{L}/fits/{name}.runs")
print(f"shared {len(shared)}, cocoef >= 1: {len(hi)}; M30_WYM {len(wym)} sets; M30_D4F {len(d4f)} sets "
      f"({sum(r in set(w_old[:200]) for r in d4f)} among W's old-mode sets, {sum(r in set(y_top[:200]) for r in d4f)} among Ying's top)")
