#!/usr/bin/env python3
"""T3: features of iso2 with VandenBerg-Clem colours (B3 = t3/out/iso2vcs.<run>) against iso2 PHOENIX (B1), MIST (B2), his
published colours (C1) and ours (A). Same runs and feature code as t3/compare.py. -> t3/vcs_check.txt"""
import sys
import numpy as np, pandas as pd
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.argv = [sys.argv[0]]
src = open(f"{H}/t3/compare.py").read().split("h5 = h5py.File")[0]
exec(src)
c = pd.read_csv(f"{H}/t3/compare.csv")
rec = []
for r in RUNS:
    B = theo_blocks(f"{H}/t3/out/iso2vcs.{r}")
    for age in (12.0, 13.0, 14.0):
        f = f_all(B[round(age * 1000)][:, 0], B[round(age * 1000)][:, 4], B[round(age * 1000)][:, 5])
        rec.append(dict(run=r, age=age, iso="B3", **f))
d = pd.concat([c, pd.DataFrame(rec)], ignore_index=True)
P = d.pivot_table(index=["run", "age"], columns="iso", values=["to_c", "rgb2.5_rel", "rgb1.5_rel", "ms_c_short", "gap", "sgb_m", "to_m"])
L = ["T3: iso2 with VandenBerg-Clem colours (B3) on our DSEP4 tracks vs the other transformations (median over 3 runs)"]
for age in (12.0, 13.0, 14.0):
    x = P.xs(age, level="age")
    L.append(f"{age:.0f} Gyr: " + "; ".join(f"{k}: B3-B2(MIST) {(x[(k,'B3')]-x[(k,'B2')]).median():+.4f}, B3-C1(his) "
                                           f"{(x[(k,'B3')]-x[(k,'C1')]).median():+.4f}, C1-C2 {(x[(k,'C1')]-x[(k,'C2')]).median():+.4f}"
                                           for k in ("to_c", "rgb2.5_rel", "rgb1.5_rel", "ms_c_short")))
open(f"{H}/t3/vcs_check.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
