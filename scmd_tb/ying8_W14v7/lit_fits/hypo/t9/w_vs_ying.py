#!/usr/bin/env python3
"""T9 login-node check: W isochrones through (a) the fit's MIST table (production) and (b) the V&C + Sirianni table of the
run (Ying's published colour transformation) against Ying's Zenodo isochrones of the same var set (cocoef >= 1), M30 and
M55 (and NGC 5466 as the agreeing control), 12 and 14 Gyr; feature code of WHY.md 2b. -> t9/w_vs_ying.txt"""
import sys
import h5py, numpy as np, pandas as pd
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from feat import BCTable, feats, mags, w_block, y_block
from hypo_rescore import FITS, load_setup_dict, t9_table
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
NR = int(sys.argv[1]) if len(sys.argv) > 1 else 15
L, rec = [], []
for fit, cl in (("M30_W", "M30"), ("M55_W", "M55"), ("NGC5466_W", "NGC5466")):
    s = load_setup_dict(f"{FITS[fit]['dir']}/setup.json")
    mist = BCTable(s["bc"])
    h5 = h5py.File(f"{E8}/zenodo/{cl}/{cl}_MC_iso.h5", "r")
    runs = [int(x) for x in open(f"{H}/runs/T9/{fit}/runs.txt").read().split()]
    runs = [r for r in runs if str(r) in h5 and h5[f"{r}/var/block0_values"][0, 20] >= 1.0][:NR]
    for r in runs:
        vcs = BCTable(t9_table(fit, r))
        for age in (12.0, 14.0):
            try:
                d = w_block(s["iso"].format(run=r), age)
                fm, fv, fy = feats(*mags(d, mist)), feats(*mags(d, vcs)), feats(*y_block(h5, r, age))
            except Exception as ex:
                print(fit, r, age, "skip", repr(ex)[:80]); continue
            rec.append(dict(fit=fit, run=r, age=age, **{f"m_{k}": fm[k] - fy[k] for k in fm},
                            **{f"v_{k}": fv[k] - fy[k] for k in fv}))
d = pd.DataFrame(rec); d.to_csv(f"{H}/t9/w_vs_ying.csv", index=False)
K = [("to_c", "TO colour"), ("to_m", "TO F606W"), ("sgb_m", "SGB F606W"), ("gap", "TO-SGB gap"), ("ms_c", "MS colour"),
     ("rgb2.5_rel", "RGB(2.5)-TO"), ("rgb1.5_rel", "RGB(1.5)-TO")]
L.append("W minus Ying (same var set, age), median over runs: W with the fit's MIST table | W with V&C+Sirianni (his transformation)")
for (fit, age), x in d.groupby(["fit", "age"]):
    L.append(f"{fit} {age:.0f} Gyr ({len(x)} runs): " + "; ".join(f"{lab} {x['m_' + k].median():+.4f} | {x['v_' + k].median():+.4f}" for k, lab in K))
open(f"{H}/t9/w_vs_ying.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
