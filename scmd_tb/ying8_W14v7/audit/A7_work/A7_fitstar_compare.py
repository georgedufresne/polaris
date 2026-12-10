"""Our ridge-cut fit stars (production pipeline, A7_common.fit_stars) vs Ying's fit-star files: counts, ranges, overlap
(matched by x, y within 0.01 px), max y (M15 truncation), and where the two selections differ in the CMD."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from A7_common import setup, fit_stars

F = "/dartfs-hpc/scratch/f007058/Files_from_Martin"
I = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs"
Y = {"M15": [f"{F}/M15_data/M15_fitstars_2dKS.dat", f"{F}/M15_data/M15_fitstars_2dKS_ZPCR.dat"],
     "47Tuc": [f"{F}/47Tuc_data/47Tuc_fitstars_2dKS.dat"],
     "NGC4147": [f"{I}/NGC4147/ying_NGC4147_fitstars_2dKS_ZPCR.dat"], "NGC5053": [f"{I}/NGC5053/ying_NGC5053_fitstars_2dKS_ZPCR.dat"],
     "NGC5466": [f"{I}/NGC5466/ying_NGC5466_fitstars_2dKS_ZPCR.dat"], "M55": [f"{I}/M55/ying_M55_fitstars_2dKS_ZPCR.dat"],
     "M30": [f"{I}/M30/ying_M30_fitstars_2dKS_ZPCR.dat"], "NGC6362": []}
for cl, files in Y.items():
    s = setup(cl)
    raw, keep, rc = fit_stars(s)
    lo, hi = s.sgb_v - s.window_dmag, s.sgb_v + s.window_dmag
    ours = raw[keep & (raw.v > lo) & (raw.v < hi)]
    print(f"== {cl}: window F606W {lo:.2f}-{hi:.2f}; ours {len(ours)} stars, colour {ours.vi.min():.3f}-{ours.vi.max():.3f}, "
          f"max y {ours.y.max():.0f}")
    for f in files:
        y = pd.read_csv(f)
        tr = cKDTree(ours[["x", "y"]].values)
        d, j = tr.query(y[["x", "y"]].values)
        match = d < 0.01
        yin = (y.v > lo) & (y.v < hi)
        print(f"  Ying {f.split('/')[-1]}: {len(y)} stars ({int(yin.sum())} in our window), V {y.v.min():.2f}-{y.v.max():.2f}, "
              f"colour {y.vi.min():.3f}-{y.vi.max():.3f}, max y {y.y.max():.0f}; in our set {match.mean():.3f}; "
              f"ours in his {len(np.unique(j[match])) / len(ours):.3f}")
        # colour difference of matched stars (zp correction difference)
        dc = y.vi.values[match] - ours.vi.values[j[match]]
        dv = y.v.values[match] - ours.v.values[j[match]]
        print(f"    matched: his - our colour median {np.median(dc):+.4f} rms {np.std(dc):.4f}; F606W median {np.median(dv):+.4f} rms {np.std(dv):.4f}")
        # where do the selections differ: stars of his not in ours by F606W region
        for a, b, lab in ((lo, s.sgb_v - 0.6, "RGB"), (s.sgb_v - 0.6, s.sgb_v + 0.6, "SGB/TO"), (s.sgb_v + 0.6, hi, "MS")):
            mh = yin & (y.v > a) & (y.v < b); mo = (ours.v > a) & (ours.v < b)
            print(f"    {lab:6s} {a:.2f}-{b:.2f}: his {int(mh.sum()):6d}, ours {int(mo.sum()):6d}, his not ours {int((mh & ~match).sum()):5d}")
