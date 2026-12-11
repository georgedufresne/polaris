#!/usr/bin/env python3
"""Summarise sgb_window_test_s*.csv: KS change with Ying's SGB 18.19 (B) and + his zp (C) vs production (A),
and an importance-reweighted strict-posterior age (normal approximation to the null: mean 0.01248, sd 0.00435 from
fits/NGC6362_refined/statistics.txt, scaled by sqrt(6300/6142) for the smaller star count; cut = mean + 3 sd).
Cells that fail in A but would pass in B are not sampled, so the shift is a lower-variance, slightly biased estimate."""
import glob
import numpy as np, pandas as pd
from scipy.stats import norm
d = pd.concat([pd.read_csv(f).assign(file=f) for f in sorted(glob.glob(
    "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/verify/F30_work/sgb_window_test_s1[0-9].csv"))], ignore_index=True)
print("reproduction |A - grid| max:", float((d.A_prod - d.ks_grid).abs().max()))
s = d[d.set == "strict_weighted"].copy()
print(f"weighted strict cells: {len(s)}")
for k in ("B_sgb1819", "C_sgb1819_hiszp"):
    dk = s[k] - s.A_prod
    b = np.polyfit(s.age, dk, 1)
    r = np.corrcoef(s.age, dk)[0, 1]
    print(f"{k}: dKS mean {dk.mean():+.5f} sd {dk.std():.5f}; slope vs age {b[0]*1e3:+.3f} e-3/Gyr (r {r:+.2f}); "
          f"KS A mean {s.A_prod.mean():.5f}, {k} mean {s[k].mean():.5f}")
m, sd = 0.01248, 0.00435
f = np.sqrt(6300 / 6142)
def wts(ks, m, sd):
    return np.where(ks <= m + 3 * sd, norm.pdf(ks, m, sd), 0.0)
wA = wts(s.A_prod.values, m, sd)
print(f"A: all sampled pass: {np.all(wA > 0)}; mean age (sampled, equal weight) {s.age.mean():.3f}")
rng = np.random.RandomState(0)
for k in ("B_sgb1819", "C_sgb1819_hiszp"):
    for lab, mm, ss in (("null unscaled", m, sd), ("null x1.013", m * f, sd * f)):
        wB = wts(s[k].values, mm, ss)
        ratio = wB / np.where(wA > 0, wA, np.nan)
        ratio = np.nan_to_num(ratio)
        mean = np.sum(s.age * ratio) / ratio.sum()
        bs = []
        a, rr = s.age.values, ratio
        for _ in range(2000):
            i = rng.randint(0, len(a), len(a))
            bs.append(np.sum(a[i] * rr[i]) / rr[i].sum() - a[i].mean())
        print(f"{k} ({lab}): reweighted mean age {mean:.3f} vs {s.age.mean():.3f}: shift {mean - s.age.mean():+.3f} "
              f"+- {np.std(bs):.3f} Gyr; cells dropping out {np.mean(wB == 0):.2%}")
b = d[d.set == "best_per_age"].groupby("age")[["ks_grid", "A_prod", "B_sgb1819", "C_sgb1819_hiszp"]].mean()
print("\nbest cell per age (production best cell, re-scored):")
print(b.to_string(float_format=lambda v: f"{v:.4f}"))
for k in ("A_prod", "B_sgb1819", "C_sgb1819_hiszp"):
    x = b[k]
    print(f"{k}: min at {x.idxmin()} Gyr; mean over 10-14 Gyr {x.loc[10:14].mean():.4f}; 8 Gyr {x.loc[8.0]:.4f}; 17 Gyr {x.loc[17.0]:.4f}")
