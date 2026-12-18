#!/usr/bin/env python3
"""Luminosity-function check (the isochrone's mass-magnitude relation): share of stars per CMD region of the residual tool
(apparent V edges 16.0/17.6/18.15/18.95/19.55/20.0 = RGB, SGB, turnoff, upper MS, lower MS; IMF dN/dM ~ M^-0.8; isochrone
only, no errors or binaries), every model at the same mu (14.75) and Ying's colours at the set's composition. W, Ying's
isochrones and real DSEP4 Monte Carlo tracks (5 test sets; three build variants) at 12-16 Gyr.
    lf_check.py -> lf_check.txt"""
import os, sys
import h5py, numpy as np
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block                     # noqa: E402
from hypo_rescore import read_var                                     # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__)); D4 = "/dartfs-hpc/scratch/f007058/ying8_d4mc"
EDGES = [16.0, 17.6, 18.15, 18.95, 19.55, 20.0]; NAMES = ["RGB", "SGB", "TO", "upMS", "loMS"]; MU = 14.75
M = {"W": "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt",
     "W Ying's Z": f"{Z}/iso_w_z1/{{run}}/isos/isochrones_example.txt",
     "D4 alex15": f"{D4}/M30_t4alex15/iso/{{run}}/isos/isochrones_example.txt",
     "D4 Ying's Z": f"{D4}/M30_t4mz/iso/{{run}}/isos/isochrones_example.txt",
     "D4 Ying's Z+alex15": f"{D4}/M30_t4alex15mz/iso/{{run}}/isos/isochrones_example.txt"}


def frac(mass, v):
    o = np.argsort(mass); m, V = mass[o], v[o] + MU
    tip = int(np.argmin(V)); m, V = m[:tip + 1], V[:tip + 1]
    mm = np.linspace(m[0], m[-1], 200000); VV = np.interp(mm, m, V); w = mm ** -0.8
    h = np.array([w[(VV >= a) & (VV < b)].sum() for a, b in zip(EDGES[:-1], EDGES[1:])])
    return h / h.sum()


runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()][:5]
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
out = [f"5 M30 test sets, mu {MU}: MODEL - Ying star fraction per region (median), then the TO share of each"]
for age in (12.0, 14.0, 15.0, 16.0):
    acc = {k: [] for k in M}
    for r in runs:
        v = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
        bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'],2):+.2f}_afe{round(v['alphafe'],2):+.2f}.npz")
        ym, yv, _ = y_block(h5, r, age); fy = frac(ym, yv)
        for k, tpl in M.items():
            f = tpl.format(run=r)
            if not os.path.exists(f):
                continue
            try:
                if k.startswith("W"):
                    d = w_block(f, age)
                else:
                    t, rows = select_age(read_isochrones(f), age, True)
                    if abs(t - age * 1e9) > 1e6:
                        continue
                    d = rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy()
                mm, vv, _ = mags(d, bc)
                acc[k].append(np.r_[frac(mm, vv) - fy, frac(mm, vv)[2], fy[2]])
            except Exception:                                        # noqa: BLE001
                pass
    for k, a in acc.items():
        if not a:
            continue
        a = np.array(a)
        out.append(f"{age:4.0f} Gyr {k:20s} ({len(a)}): " + " ".join(f"{n} {np.median(a[:, i]):+.4f}" for i, n in enumerate(NAMES))
                   + f" | TO share model {np.median(a[:, 5]):.3f} Ying {np.median(a[:, 6]):.3f}")
txt = "\n".join(out); open(f"{Z}/lf_check.txt", "w").write(txt + "\n"); print(txt)
