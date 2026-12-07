#!/usr/bin/env python3
"""Check the W v7 isochrone files of a cluster: every run in runs_<cluster>.txt has isos/isochrones_example.txt with
all the cluster's ages (47 Tuc 61, M15 71) and, per age, a point count within 90 % of its neighbours' mean (the
iso_truncation rule of ../iso_truncation/scan.sh). Writes complete_<cluster>.txt (runs passing), incomplete_<cluster>.txt
(missing or short files: rerun these) and truncated_<cluster>.tsv (run, age, points, neighbour mean).
    check_iso.py CLUSTER"""
import sys

import numpy as np

G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
cl = sys.argv[1]
nexp = {"47tuc": 61, "m15": 71, "m15w1000": 61}.get(cl, 91)   # the ying8 clusters (*w1000): 8-17 Gyr, 91 ages
runs = open(f"{G}/runs_{cl}.txt").read().split()
ok, bad, trunc = [], [], []
for r in runs:
    p = f"{G}/iso_{cl}/{r}/isos/isochrones_example.txt"
    try:
        ages = np.loadtxt(p, comments="#", usecols=1)
    except Exception:
        bad.append(r)
        continue
    a, n = np.unique(np.round(ages / 1e9, 1), return_counts=True)
    if len(a) != nexp:
        bad.append(r)
        continue
    for k in range(len(a)):
        nb = [n[j] for j in (k - 1, k + 1) if 0 <= j < len(a)]
        if n[k] < 0.9 * np.mean(nb):
            trunc.append((r, a[k], n[k], np.mean(nb)))
    ok.append(r)
open(f"{G}/complete_{cl}.txt", "w").write("".join(f"{r}\n" for r in ok))
open(f"{G}/incomplete_{cl}.txt", "w").write("".join(f"{r}\n" for r in bad))
open(f"{G}/truncated_{cl}.tsv", "w").write("run\tage\tpoints\tneighbour_mean\n" + "".join(f"{r}\t{a}\t{n}\t{m:.0f}\n" for r, a, n, m in trunc))
print(f"{cl}: {len(ok)} of {len(runs)} runs complete ({nexp} ages); {len(bad)} missing/short; {len(trunc)} truncated ages "
      f"in {len(set(t[0] for t in trunc))} runs")
