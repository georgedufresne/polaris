#!/usr/bin/env python3
"""Diagnostics of M. Ying's published-rule posteriors (Gaussian weight in KS - KS_min, s = 0.003) from his own 2D-KS
files: (1) weight on the prior-box edges (mu within 0.01 of a bound, E within 0.002 of a bound) and on the age grid ends;
(2) the cocoef split: best KS of cocoef >= 1 and cocoef < 1 sets, and the age the cocoef < 1 half would give if ranked
against its own best (what the conductive-opacity switch costs); (3) mixing length / [a/Fe] of the weighted sets. MC inputs from zvar_<CL>.csv (cache_zenodo_var.py).
    ying_posterior_diagnostics.py > ying_posterior_diagnostics.txt"""
import numpy as np
import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
FILES = {"NGC4147": ("NGC4147/utile/NGC4147_chi2_vorbin.csv", 16.2, 16.5, 0.0, 0.03),
         "NGC5053": ("NGC5053/utiles/NGC5053_chi2_2dKS.csv", 16.1, 16.4, 0.0, 0.03),
         "NGC5466": ("NGC5466/utiles/NGC5466_chi2_2dKS.csv", 15.95, 16.25, 0.0, 0.03),
         "M55": ("M55/utile/M55_2dks_chi2.csv", 13.8, 14.1, 0.08, 0.15),
         "M30": ("M30/utile/M30_chi2_2dks.csv", 14.6, 14.9, 0.0, 0.10)}
S = 0.003


def wstats(d, w, keys=("age", "FeH", "CMIXLA", "alphafe", "dm", "red")):
    w = np.asarray(w, float)
    w = w / w.sum()
    out = []
    for k in keys:
        m = np.nansum(w * d[k])
        s = np.sqrt(np.nansum(w * (d[k] - m) ** 2))
        out.append(f"{k} {m:.3f}+-{s:.3f}")
    return "  ".join(out) + f"  n_eff {1 / np.sum(w ** 2):.0f}"


for cl, (f, dlo, dhi, rlo, rhi) in FILES.items():
    d = pd.read_csv(f"{C}/{f}")
    d = d[d.chi2 < 1].copy()
    d["age"] = d.age / 1000
    zv = pd.read_csv(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_work/zvar_{cl}.csv").set_index("mc_num")
    for k in ("FeH", "CMIXLA", "alphafe", "cocoef"):
        d[k] = d.mc_num.map(zv[k])
    best = d.chi2.min()
    w = np.exp(-0.5 * ((d.chi2 - best) / S) ** 2)
    W = w / w.sum()
    print(f"== {cl}: {len(d)} cells; rule s={S}: " + wstats(d, w))
    print(f"   weight at mu bottom {W[d.dm < dlo + 0.01].sum():.2f}, mu top {W[d.dm > dhi - 0.01].sum():.2f}, "
          f"E bottom {W[d.red < rlo + 0.002].sum():.2f}, E top {W[d.red > rhi - 0.002].sum():.2f}, "
          f"age 8.0 {W[d.age <= 8.0].sum():.3f}, age >= 15.6 {W[d.age >= 15.6].sum():.3f}")
    hi, lo = d[d.cocoef >= 1], d[d.cocoef < 1]
    print(f"   cocoef>=1: {hi.mc_num.nunique()} runs, best KS {hi.chi2.min():.4f}, weight {W[d.cocoef >= 1].sum():.3f}; "
          f"cocoef<1: {lo.mc_num.nunique()} runs, best KS {lo.chi2.min():.4f} (+{(lo.chi2.min() - best) / S:.1f} s)")
    wl = np.exp(-0.5 * ((lo.chi2 - lo.chi2.min()) / S) ** 2)
    print(f"   cocoef<1 half ranked against its own best: " + wstats(lo, wl))
    print("   best KS by age, cocoef>=1 / <1: " + " ".join(
        f"{a:.0f}:{hi[hi.age == a].chi2.min():.4f}/{lo[lo.age == a].chi2.min():.4f}" for a in range(8, 17)))
