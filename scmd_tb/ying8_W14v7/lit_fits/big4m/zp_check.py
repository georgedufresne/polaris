#!/usr/bin/env python3
"""How big is our colour zero-point map for each VCBOX99 cluster, and how many fit stars does our ridge cut keep?
(M15 is the one cluster Martin fitted without a zero-point map.)   zp_check.py -> zp_check.txt"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scmd4m as B
L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = []
for cl in ["M15", "M30", "M55A", "NGC4147", "NGC5053"]:
    s, ctx = B.load(f"{L}/fits/{cl}_VCBOX99")
    obs = ctx.obs3                      # (colour, F606W) in the KS window after the map
    raw = pd.read_csv(s.obs_raw, sep=r"\s+")
    corr = np.asarray(ctx.zp_map)
    v = raw["Vvega"].values
    lo, hi = s.sgb_v - 2, s.sgb_v + 2
    m = (v > lo) & (v < hi) & np.isfinite(corr)
    q = np.nanpercentile(corr[m], [5, 16, 50, 84, 95])
    # colour correction against magnitude (does the map change the CMD shape?)
    bins = np.arange(lo, hi + 0.01, 0.5)
    prof = [np.nanmedian(corr[m & (v >= a) & (v < b)]) for a, b in zip(bins[:-1], bins[1:])]
    out.append(f"{cl:8s} n_obs in KS window {len(obs):6d}; colour map over the window: median {q[2]:+.4f}, 16-84% "
               f"[{q[1]:+.4f}, {q[3]:+.4f}], 5-95% [{q[0]:+.4f}, {q[4]:+.4f}]; median by 0.5 mag from V {lo:.2f}: "
               + " ".join(f"{p:+.4f}" for p in prof))
    print(out[-1], flush=True)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "zp_check.txt"), "w").write("\n".join(out) + "\n")
