#!/usr/bin/env python3
"""Which posterior rule turns M. Ying's own 2D-KS results (his per-(run, age) best fits, Catherine/<cl>/utile/*.csv,
built by his combine_files.py from outchi2/) into his published Table 7 numbers? Rules: all (run, age) cells weighted
by a Gaussian in KS above the best (sigma s), and uniform over cells with KS <= q x best. [Fe/H] from his Zenodo var.
    ying_rule_check.py"""
import h5py
import numpy as np
import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
FILES = {"NGC4147": "NGC4147/utile/NGC4147_chi2_vorbin.csv", "NGC5053": "NGC5053/utiles/NGC5053_chi2_2dKS.csv",
         "NGC5466": "NGC5466/utiles/NGC5466_chi2_2dKS.csv", "M55": "M55/utile/M55_2dks_chi2.csv",
         "M30": "M30/utile/M30_chi2_2dks.csv"}
PUB = {"NGC4147": (12.48, 0.54, -1.74, 16.48, 0.01), "NGC5053": (13.14, 0.54, -2.31, 16.25, 0.01),
       "NGC5466": (11.82, 0.73, -1.93, 16.14, 0.02), "M55": (12.22, 0.56, -1.77, 14.03, 0.10),
       "M30": (12.57, 0.54, -2.20, 14.81, 0.03)}
for cl, f in FILES.items():
    d = pd.read_csv(f"{C}/{f}")
    d = d[d.chi2 < 1].copy()
    d["age"] = d.age / 1000
    h = h5py.File(f"{Z}/{cl}/{cl}_MC_iso.h5", "r")
    feh = {r: h[f"{r}/var/block0_values"][0, 0] for r in d.mc_num.unique() if f"{r}" in h}
    d["FeH"] = d.mc_num.map(feh)
    best = d.chi2.min()
    pa = d.groupby("age").chi2.min()
    p = PUB[cl]
    print(f"== {cl}: {len(d)} cells, {d.mc_num.nunique()} runs, best KS {best:.4f}; published {p[0]} +- {p[1]}, "
          f"[Fe/H] {p[2]}, mu {p[3]}, E {p[4]}")
    print("   best KS / overall best by age: " + " ".join(f"{a:.0f}:{v / best:.2f}" for a, v in pa.items() if abs(a - round(a)) < 1e-6))

    def show(name, w):
        w = np.asarray(w, float); w = w / w.sum()
        r = []
        for k in ("age", "FeH", "dm", "red"):
            m = np.nansum(w * d[k]); s = np.sqrt(np.nansum(w * (d[k] - m) ** 2)); r.append(f"{k} {m:.3f}+-{s:.3f}")
        print(f"   {name:28s} " + "  ".join(r) + f"  n_eff {1 / np.sum(w ** 2):.0f}")
    for s in (0.002, 0.003, 0.004):
        show(f"Gaussian sigma {s}", np.exp(-0.5 * ((d.chi2 - best) / s) ** 2))
    for q in (1.3, 1.5):
        show(f"KS <= {q} x best", (d.chi2 <= q * best).astype(float))
