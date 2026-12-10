#!/usr/bin/env python3
"""47 Tuc: what do M. Ying's on-disk results give under the rule that reproduces his other Table 7 rows?
(a) his 2D-KS output directory 47Tuc/outchi2 (combined here, tuc_outchi2_2dks.csv: 38,264 cells, Sep 2024),
(b) his Voronoi file 47Tuc/utiles/47Tuc_vorbin_chi2.csv. Published: Voronoi 11.89 +- 0.84 (mu 13.37, E 0.02),
2D KS 11.76 +- 0.76 (mu 13.40, E 0.02).   tuc_rules.py > tuc_rules.txt"""
import numpy as np
import pandas as pd


def show(d, name, w):
    w = np.asarray(w, float)
    w = w / w.sum()
    r = []
    for k in ("age", "dm", "red"):
        m = np.sum(w * d[k])
        s = np.sqrt(np.sum(w * (d[k] - m) ** 2))
        r.append(f"{k} {m:.3f}+-{s:.3f}")
    print(f"   {name:28s} " + "  ".join(r) + f"  n_eff {1 / np.sum(w ** 2):.0f}")


for fn in ("tuc_outchi2_2dks.csv", "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/47Tuc/utiles/47Tuc_vorbin_chi2.csv"):
    d = pd.read_csv(fn)
    d = d[d.chi2 < (1 if "2dks" in fn else 1e9)].copy()
    d["age"] = d.age / 1000
    best = d.chi2.min()
    na = d.groupby("mc_num").age.nunique()
    print(f"== {fn}: {len(d)} cells, {d.mc_num.nunique()} runs ({(na >= 50).sum()} with >= 50 of 51 ages), best {best:.4f}")
    print("   best stat by age: " + " ".join(f"{a:.0f}:{v:.4f}" for a, v in d.groupby("age").chi2.min().items() if abs(a - round(a)) < 1e-6))
    for s in (0.001, 0.002, 0.003, 0.005):
        show(d, f"Gaussian sigma {s}", np.exp(-0.5 * ((d.chi2 - best) / s) ** 2))
    for f in (0.05, 0.1, 0.25, 0.5):
        show(d, f"Gaussian sigma {f} x best", np.exp(-0.5 * ((d.chi2 - best) / (f * best)) ** 2))
    full = d[d.mc_num.isin(na[na >= 50].index)]
    show(full, "complete runs, sigma 0.1 x best", np.exp(-0.5 * ((full.chi2 - best) / (0.1 * best)) ** 2))
