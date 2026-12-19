#!/usr/bin/env python3
"""Completeness, block validity and age limits of one cluster's W ext + v8 isochrones (gen_gc_iso_v8.py), 2026-12-19.
For every run of the cluster's run list:
  - complete: the file exists and has every age of the cluster's grid (91 ages 8-17 Gyr; 47 Tuc 61 ages 8-14);
  - valid: every age block starts at EEP <= 260, has >= 90 % of the median row count of its 4 nearest ages, log L <= 5,
    finite values, and a non-zero lowest mass step (the checks that caught the broken / plateau blocks of the agehead_v8
    test, compare/agehead_v8/check_blocks.py and check_bottom.py).
Writes runs_ok_<KEY>.txt (complete and valid), incomplete_<KEY>.txt (missing or short: to regenerate), invalid_<KEY>.txt
(run + the failing blocks) and age_limits_<KEY>.json with the rule of gc_v7/age_limits_W.py (a block is usable if it has
>= 30 points, max log L > 1.5 and lowest mass < 0.6 Msun; the limit is the first unusable age from START up, or TOP + 0.1).
    [ISO_ROOT=DIR] [OUT_TAG=NAME] [OUT_DIR=DIR] check_v8.py KEY RUNLIST TOP [START]          -> one summary line"""
import json
import os
import sys

import numpy as np
import pandas as pd

G = os.environ.get("ISO_ROOT", "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8")   # ISO_ROOT: another generator folder (gc_h8)
key, runlist, top = sys.argv[1], sys.argv[2], float(sys.argv[3])
TAG = os.environ.get("OUT_TAG", key)      # OUT_TAG / OUT_DIR: name and folder of the output lists (a subset of a cluster)
OD = os.environ.get("OUT_DIR", G)
start = float(sys.argv[4]) if len(sys.argv) > 4 else 8.0
grid = np.round(np.arange(start, top + 0.01, 0.1), 1)
ok, incomplete, invalid, lim = [], [], [], {}
for r in [int(x) for x in open(runlist).read().split()]:
    f = f"{G}/iso_{key}/{r}/isos/isochrones_example.txt"
    if not os.path.exists(f) or os.path.getsize(f) < 1e6:
        incomplete.append(f"{r} missing"); continue
    a = pd.read_csv(f, sep=r"\s+", comment="#", header=None, usecols=[0, 1, 2, 7, 10])
    a.columns = ["eep", "age", "m", "logL", "logT"]
    a["age"] = np.round(a.age / 1e9, 1)
    gb = a.groupby("age")
    ages = np.array(sorted(gb.groups))
    if len(ages) != len(grid) or not np.allclose(ages, grid):
        incomplete.append(f"{r} {len(ages)} of {len(grid)} ages"); continue
    n = gb.size().reindex(ages).values
    e0 = gb.eep.min().reindex(ages).values
    lmax = gb.logL.max().reindex(ages).values
    bad = []
    if not np.isfinite(a[["eep", "m", "logL", "logT"]].values).all():
        bad.append("non-finite values")
    for k, age in enumerate(ages):
        nb = np.r_[n[max(0, k - 2):k], n[k + 1:k + 3]]
        m = np.sort(gb.get_group(age).m.values)
        why = []
        if e0[k] > 260: why.append(f"starts EEP {e0[k]:.0f}")
        if n[k] < 0.9 * np.median(nb): why.append(f"{n[k]} rows vs ~{np.median(nb):.0f}")
        if lmax[k] > 5: why.append(f"log L max {lmax[k]:.1f}")
        if len(m) < 2 or m[1] <= m[0]: why.append("lowest mass step 0")
        if why:
            bad.append(f"{age:.1f}: " + ", ".join(why))
    if bad:
        invalid.append(f"{r} " + "; ".join(bad)); continue
    ok.append(r)
    # age limit: gc_v7/age_limits_W.py's rule
    g = a.groupby("age").agg(n=("m", "size"), mmin=("m", "min"), lmax=("logL", "max")).reindex(grid)
    u = ~((g.n >= 30) & (g.lmax > 1.5) & (g.mmin < 0.6))
    lim[r] = float(g.index[u.values][0]) if u.any() else round(top + 0.1, 1)
open(f"{OD}/runs_ok_{TAG}.txt", "w").write("".join(f"{r}\n" for r in ok))
open(f"{OD}/incomplete_{TAG}.txt", "w").write("".join(f"{x}\n" for x in incomplete))
open(f"{OD}/invalid_{TAG}.txt", "w").write("".join(f"{x}\n" for x in invalid))
json.dump({str(k): v for k, v in sorted(lim.items())}, open(f"{OD}/age_limits_{TAG}.json", "w"), indent=0)
v = np.array(list(lim.values())) if lim else np.array([np.nan])
print(f"check_v8 {TAG}: {len(ok)} ok, {len(incomplete)} incomplete, {len(invalid)} invalid; age limits: "
      f"{np.sum(v > top)} usable to {top} Gyr, lowest {np.nanmin(v):.1f}")
