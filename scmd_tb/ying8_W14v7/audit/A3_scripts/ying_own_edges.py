#!/usr/bin/env python3
"""A3 audit: where do Martin Ying's own 2D-KS best (dm, red) values sit in his boxes?  Each row of his combined
result files is one (MC set, age) with gp_minimize's best (dm, red) and the KS value ('chi2' column).
Reports, for the best 1 % and 5 % of rows (lowest KS) and for the best age per MC set, the share at the box edges
and the mean dm/red/age.  Read-only."""
import numpy as np
import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
FILES = [("M30", f"{C}/M30/utile/M30_chi2_2dks.csv", (14.6, 14.9), (0.0, 0.10)),
         ("M55", f"{C}/M55/utile/M55_2dks_chi2.csv", (13.8, 14.1), (0.08, 0.15)),
         ("M55 wide", f"{C}/M55/utile/M55_chi2_2dks_wide_range.csv", None, None),
         ("NGC5053", f"{C}/NGC5053/utiles/NGC5053_chi2_2dKS.csv", (16.1, 16.4), (0.0, 0.03)),
         ("NGC5466", f"{C}/NGC5466/utiles/NGC5466_chi2_2dKS.csv", (15.95, 16.25), (0.0, 0.03))]
for name, f, mb, eb in FILES:
    d = pd.read_csv(f).dropna()
    d = d[np.isfinite(d.chi2)]
    if mb is None:
        mb, eb = (d.dm.min(), d.dm.max()), (d.red.min(), d.red.max())
    print(f"== {name}: {f.split('Catherine/')[1]}  rows {len(d)}, MC sets {d.mc_num.nunique()}, ages "
          f"{d.age.min()/1e3:.1f}-{d.age.max()/1e3:.1f} Gyr; dm range in file {d.dm.min():.3f}-{d.dm.max():.3f}, "
          f"red {d.red.min():.4f}-{d.red.max():.4f}; box used {mb} {eb}")
    tm, te = 0.005, 0.001
    best_per_mc = d.loc[d.groupby("mc_num").chi2.idxmin()]
    for lab, sub in (("best 1% rows", d.nsmallest(max(10, len(d) // 100), "chi2")),
                     ("best 5% rows", d.nsmallest(max(10, len(d) // 20), "chi2")),
                     ("best age per MC set, best 10% of sets", best_per_mc.nsmallest(max(10, len(best_per_mc) // 10), "chi2")),
                     ("best 50 rows", d.nsmallest(50, "chi2"))):
        print(f"   {lab:40s} n {len(sub):6d}  KS {sub.chi2.min():.4f}-{sub.chi2.max():.4f}  age {sub.age.mean()/1e3:6.2f}"
              f" +- {sub.age.std()/1e3:4.2f}  dm {sub.dm.mean():.3f} +- {sub.dm.std():.3f}  red {sub.red.mean():.4f}"
              f" | dm at top {np.mean(sub.dm >= mb[1] - tm):.2f} bottom {np.mean(sub.dm <= mb[0] + tm):.2f}; red at top "
              f"{np.mean(sub.red >= eb[1] - te):.2f} bottom {np.mean(sub.red <= eb[0] + te):.2f}")
