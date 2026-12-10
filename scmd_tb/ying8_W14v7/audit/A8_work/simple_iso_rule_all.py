#!/usr/bin/env python3
"""Control for the NGC 5053 finding: apply the same Gaussian rule (sigma 0.003 in the statistic) to M. Ying's
fiducial-line ('simple_iso') result files of the other clusters, to see whether they also happen to give the published
2D-KS numbers (they should not).   simple_iso_rule_all.py > simple_iso_rule_all.txt"""
import h5py
import numpy as np
import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
F = {"M30": "M30/utile/M30_chi2_simple_iso.csv", "M55": "M55/utile/M55_chi2_simple_iso.csv",
     "NGC5466": "NGC5466/utiles/NGC5466_chi2_simple_iso.csv", "NGC5053": "NGC5053/utiles/NGC5053_chi2_simple_iso.csv"}
PUB = {"M30": "12.57 +- 0.54, -2.20, 14.81, 0.03", "M55": "12.22 +- 0.56, -1.77, 14.03, 0.10",
       "NGC5466": "11.82 +- 0.73, -1.93, 16.14, 0.02", "NGC5053": "13.14 +- 0.54, -2.31, 16.25, 0.01"}
for cl, f in F.items():
    d = pd.read_csv(f"{C}/{f}")
    d["age"] = d.age / 1000
    h = h5py.File(f"{Z}/{cl}/{cl}_MC_iso.h5", "r")
    fm = {r: h[f"{r}/var/block0_values"][0, 0] for r in d.mc_num.unique() if f"{r}" in h}
    d["FeH"] = d.mc_num.map(fm)
    best = d.chi2.min()
    w = np.exp(-0.5 * ((d.chi2 - best) / 0.003) ** 2)
    w = w / w.sum()
    r = []
    for k in ("age", "FeH", "dm", "red"):
        m = np.nansum(w * d[k])
        s = np.sqrt(np.nansum(w * (d[k] - m) ** 2))
        r.append(f"{k} {m:.3f}+-{s:.3f}")
    print(f"{cl:8s} simple_iso, sigma 0.003: " + "  ".join(r) + f"   | published 2D KS: {PUB[cl]}")
