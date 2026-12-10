#!/usr/bin/env python3
"""Compare the Monte Carlo inputs in M. Ying's Zenodo var tables (first 2,500 sets per cluster) with his paper's
Table 1 (universal MC inputs) and Table 4 ([Fe/H], [alpha/Fe] priors). Prints mean/sd/min/max per column, KTTAU
shares, the [alpha/Fe] value counts, and the share of sets with cocoef >= 1.   zenodo_var_vs_tables.py > zenodo_var_vs_tables.txt"""
import h5py
import numpy as np
import pandas as pd

Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
T4 = {"M30": (-2.31, 0.10, 0.40, 0.1), "M55": (-1.90, 0.10, 0.40, 0.1), "NGC4147": (-1.82, 0.10, 0.38, 0.10),
      "NGC5053": (-2.25, 0.12, 0.35, 0.11), "NGC5466": (-2.00, 0.15, 0.21, 0.11), "NGC6362": (-1.08, 0.05, 0.32, 0.03)}
T1 = ("Table 1: Y=0.2465(25)+dY/dZ Z (dY/dZ 1.75-2.5); CMIXLA U(1.0,2.5); FGRY,FGRZ U(0.5,1.3); KTTAU 1/3 each; "
      "alexcoef U(0.7,1.3); opalcoef2 N(1,0.03); plascoef N(1,0.05); cocoef N(1,0.20); ALPHAE,ALPHAC U(0,0.2); "
      "pp N(4.07e-22,0.04e-22)->x N(1,0.0098); He3He3 5150+-500 (x N(1,0.097)); He3He4 0.54+-0.03 (x N(1,0.056)); "
      "pC12 1.45+-0.50 (x N(1,0.34)); pC13 5.50+-1.20 (x N(1,0.22)); pN14 3.32+-0.11 (x N(1,0.033)); pO16 9.40+-0.80 (x N(1,0.085))")
print(T1)
for cl, (fm, fs, am, asd) in T4.items():
    h = h5py.File(f"{Z}/{cl}/{cl}_MC_iso.h5", "r")
    keys = list(h.keys())[:2500]  # first 2500 sets in key order (time limit)
    cols = [c.decode() for c in h[f"{keys[0]}/var/block0_items"][:]]
    v = np.array([h[f"{k}/var/block0_values"][0] for k in keys])
    d = pd.DataFrame(v, columns=cols)
    print(f"\n== {cl}: {len(d)} sets ({keys[0]}..{keys[-1]}); Table 4 [Fe/H] {fm} +- {fs}, [a/Fe] {am} +- {asd}")
    for c in cols:
        x = d[c]
        print(f"   {c:26s} mean {x.mean():10.4g} sd {x.std():9.3g} min {x.min():10.4g} max {x.max():10.4g}")
    print("   alphafe values: " + ", ".join(f"{a:.1f}: {n}" for a, n in d.alphafe.round(2).value_counts().sort_index().items()))
    print("   KTTAU: " + ", ".join(f"{a:.0f}: {n}" for a, n in d.KTTAU.value_counts().sort_index().items()))
    print(f"   cocoef >= 1: {np.mean(d.cocoef >= 1):.3f}")
