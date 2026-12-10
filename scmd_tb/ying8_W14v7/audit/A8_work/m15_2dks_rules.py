#!/usr/bin/env python3
"""M15: M. Ying's on-disk 2D-KS results (Catherine/M15/outchi2_2dks_rerun, 218,911 cells, combined by combine_outchi2.py
into m15_outchi2_2dks_rerun_all.csv) and his Voronoi file (M15/utile/M15_vorbin_chi2.csv) under the Gaussian rule that
reproduces his other Table 7 rows. Published: Voronoi 13.23 +- 0.51 (mu 15.45, E 0.08); 2D KS 13.39 +- 0.39
(mu 15.49 +- 0.03, E 0.08 +- 0.01). Also box-edge weights.   m15_2dks_rules.py > m15_2dks_rules.txt"""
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
    edge = (f"w(mu>=15.59) {w[d.dm >= 15.59].sum():.2f} w(mu<=15.31) {w[d.dm <= 15.31].sum():.2f} "
            f"w(E<=0.082) {w[d.red <= 0.082].sum():.2f}")
    print(f"   {name:28s} " + "  ".join(r) + f"  n_eff {1 / np.sum(w ** 2):.0f}  {edge}")


for fn in ("m15_outchi2_2dks_rerun_all.csv", "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/utile/M15_vorbin_chi2.csv"):
    d = pd.read_csv(fn)
    n0 = len(d)
    d = d[d.chi2 < (1 if "2dks" in fn else 1e9)].copy()
    d["age"] = d.age / 1000
    na = d.groupby("mc_num").age.nunique()
    best = d.chi2.min()
    print(f"== {fn}: {n0} cells ({len(d)} with stat < 1), {d.mc_num.nunique()} runs ({(na >= 40).sum()} with >= 40 of 41 ages), "
          f"mu {d.dm.min():.3f}-{d.dm.max():.3f}, E {d.red.min():.4f}-{d.red.max():.4f}, best {best:.4f}")
    print(f"   cells exactly at the (15.6, 0.08) corner: {np.mean(np.isclose(d.dm, 15.6) & np.isclose(d.red, 0.08)):.3f}; "
          f"at E = 0.08: {np.mean(np.isclose(d.red, 0.08)):.3f}")
    print("   best stat by age: " + " ".join(f"{a:.0f}:{v:.4f}" for a, v in d.groupby("age").chi2.min().items() if abs(a - round(a)) < 1e-6))
    for s in (0.001, 0.002, 0.003, 0.005):
        show(d, f"Gaussian sigma {s}", np.exp(-0.5 * ((d.chi2 - best) / s) ** 2))
    for f in (0.05, 0.1, 0.25):
        show(d, f"Gaussian sigma {f} x best", np.exp(-0.5 * ((d.chi2 - best) / (f * best)) ** 2))
