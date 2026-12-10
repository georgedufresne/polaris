#!/usr/bin/env python3
"""Summarise every per-(run, age) result table of M. Ying (Catherine/<CL>/utile*/*.csv): rows, runs, run range,
ages, dm / red ranges (= the prior box his code actually used), fraction of cells on the box edges, KS/chi2 stats.
    utile_summary.py > utile_summary.txt"""
import glob
import numpy as np
import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
for f in sorted(glob.glob(f"{C}/*/utile*/*.csv")):
    d = pd.read_csv(f)
    if "dm" not in d:
        continue
    lo, hi = d.dm.min(), d.dm.max()
    rlo, rhi = d.red.min(), d.red.max()
    na = d.groupby("mc_num").age.nunique()
    good = d[d.chi2 < 1]
    best = good.nsmallest(50, "chi2") if len(good) else d.nsmallest(50, "chi2")
    print(f"== {f[len(C)+1:]}")
    print(f"   rows {len(d)}, runs {d.mc_num.nunique()} ({d.mc_num.min()}-{d.mc_num.max()}), ages {d.age.min()}-{d.age.max()} "
          f"({d.age.nunique()}), runs with all ages {np.sum(na == d.age.nunique())}, dup (run,age) {d.duplicated(['mc_num','age']).sum()}")
    print(f"   dm {lo:.4f}-{hi:.4f}  red {rlo:.5f}-{rhi:.5f}  stat min {d.chi2.min():.5f} median {d.chi2.median():.4f} n(stat>=1) {(d.chi2>=1).sum()}")
    e = lambda x, v: np.isclose(x, v, atol=1e-4)
    print(f"   best-50 cells: age {best.age.mean()/1e3:.2f}+-{best.age.std()/1e3:.2f}, dm {best.dm.mean():.3f}, red {best.red.mean():.4f}; "
          f"on dm top {e(best.dm, hi).mean():.2f}, dm bottom {e(best.dm, lo).mean():.2f}, red bottom {e(best.red, rlo).mean():.2f}, red top {e(best.red, rhi).mean():.2f}")
