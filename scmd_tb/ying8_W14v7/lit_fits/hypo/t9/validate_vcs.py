#!/usr/bin/env python3
"""T9 validation: the V&C table (make_vcs_bc.py) applied to Ying's own theoretical M15 isochrones (log L, log Teff,
log g of Catherine/M15/outiso/feh227.<run>, at his header [Fe/H] and [a/Fe]) must reproduce his published F606W and
F606W-F814W. Residuals along the isochrone (his - table) for M606 < 7, 12 and 14 Gyr. -> t9/validate_vcs.txt"""
import sys
import numpy as np, pandas as pd
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from feat import BCTable, feats, theo_blocks
L = []
for run, feh, afe in ((10010, -2.29, 0.4), (10027, -2.22, 0.4), (10011, -2.34, 0.2)):
    bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{feh:+.2f}_afe{afe:+.2f}.npz")
    for age in (12000, 14000):
        B = theo_blocks(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{run}")[age]
        mass, logL, logT, logg, m606, col = B.T
        m = bc.absolute(pd.DataFrame({"initial_mass": mass, "log_L": logL, "log_Teff": logT, "log_g": logg}))
        p606, pcol = np.asarray(m["F606W"]), np.asarray(m["F606W"] - m["F814W"])
        s = m606 < 7
        d6, dc = (m606 - p606)[s], (col - pcol)[s]
        fh, fp = feats(mass, m606, col), feats(mass, p606, pcol)
        L.append(f"run {run} {age / 1000:.0f} Gyr: NaN {int(np.isnan(dc).sum())} of {s.sum()}; colour his-table median "
                 f"{np.nanmedian(dc):+.4f} max|.| {np.nanmax(np.abs(dc)):.4f}; F606W median {np.nanmedian(d6):+.4f} max|.| "
                 f"{np.nanmax(np.abs(d6)):.4f}; features his-table: TO c {fh['to_c'] - fp['to_c']:+.4f}, RGB(2.5)-TO "
                 f"{fh['rgb2.5_rel'] - fp['rgb2.5_rel']:+.4f}, SGB m {fh['sgb_m'] - fp['sgb_m']:+.4f}, gap {fh['gap'] - fp['gap']:+.4f}")
open(f"{H}/t9/validate_vcs.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
