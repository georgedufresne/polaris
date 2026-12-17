#!/usr/bin/env python3
"""5 M30 test sets: W (as fitted, our Z) and real DSEP4 Monte Carlo tracks (3 variants of Ying's build differences) minus
Ying's isochrone at the same age (12, 14 Gyr) and Ying's best (mu, E), Ying's colours at the set's composition; rounding-
free measures of same_isochrones.py (colour at fixed V on MS/RGB, V at fixed colour on the SGB; models rounded to 0.001).
    d4_vs_w_resid.py -> d4_vs_w_resid.txt"""
import os, sys
import h5py, numpy as np
Z = os.path.dirname(os.path.abspath(__file__))
src = open(f"{Z}/same_isochrones.py").read()
exec(src.split("runs = [int(x)")[0])            # imports, constants, best_cells, branches, resid
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
D4 = "/dartfs-hpc/scratch/f007058/ying8_d4mc"
M = {"W (as fitted)": WISO, "W at Ying's Z (z-factor 1.0)": f"{Z}/iso_w_z1/{{run}}/isos/isochrones_example.txt", "D4 alexcoef 1.5": f"{D4}/M30_t4alex15/iso/{{run}}/isos/isochrones_example.txt",
     "D4 Ying's Z": f"{D4}/M30_t4mz/iso/{{run}}/isos/isochrones_example.txt",
     "D4 Ying's Z + alexcoef 1.5": f"{D4}/M30_t4alex15mz/iso/{{run}}/isos/isochrones_example.txt"}
runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()][:5]
by = best_cells("M30_yingiso_refined", runs)
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
out = ["model - Ying, same set and age, at Ying's best (mu, E) of the set; median over the 5 test sets: MS colour | RGB colour | SGB V"]
for age in (12.0, 14.0):
    acc = {k: [] for k in M}
    for r in runs:
        v = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
        bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz")
        y = by.loc[r]
        m, v6, c = y_block(h5, r, age)
        Y = branches(m, v6 + y.distance_modulus, c + y.extinction_ebv)
        for k, tpl in M.items():
            if not os.path.exists(tpl.format(run=r)):
                continue
            if k.startswith("W"):
                d = w_block(tpl.format(run=r), age)
            else:
                a, rows = select_age(read_isochrones(tpl.format(run=r)), age, True)
                d = rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy()
            mm, vv, cc = mags(d, bc)
            q = resid(branches(mm, np.round(vv, 3) + y.distance_modulus, np.round(cc, 3) + y.extinction_ebv), Y)
            acc[k].append([np.nanmean(q[0][1]), np.nanmean(q[1][1]), np.nanmean(q[2][1])])
    for k, a in acc.items():
        if not a:
            continue
        a = np.array(a)
        out.append(f"{age:4.0f} Gyr {k:28s} MS {np.median(a[:, 0]):+.4f} | RGB {np.median(a[:, 1]):+.4f} | SGB V {np.median(a[:, 2]):+.4f}"
                   f"   (per set SGB: {' '.join(f'{x:+.3f}' for x in a[:, 2])})")
txt = "\n".join(out); open(f"{Z}/d4_vs_w_resid.txt", "w").write(txt + "\n"); print(txt)
