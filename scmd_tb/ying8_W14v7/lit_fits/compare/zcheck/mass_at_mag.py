#!/usr/bin/env python3
"""What the sCMD code actually uses: make_scmd_ast sorts the isochrone points by mass and interpolates F606W, F814W
linearly in mass; stars are IMF draws in mass. So the star counts per CMD region are set by mass(M606) on the
MS/turnoff and by how the post-turnoff points are ordered in mass. For 17 M30 sets, W (as fitted) vs Ying's isochrone,
Ying's colours at the set's composition:
  (1) mass at fixed M606 on the main sequence / turnoff (3.4 ... 5.25), W - Ying, 12 and 16 Gyr;
  (2) monotonicity of mass along the isochrone (number and size of mass reversals) and point density near the turnoff.
    mass_at_mag.py -> mass_at_mag.txt"""
import os, sys
import h5py, numpy as np
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block                     # noqa: E402
from hypo_rescore import read_var                                     # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
MAGS = (3.4, 3.8, 4.2, 4.5, 4.8, 5.25)
runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()]
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")


def ms_mass(m, v, c):
    """mass at fixed M606 on the MS + turnoff branch (points up to the bluest point, in isochrone order)"""
    i = int(np.argmin(np.where(m < 1.2, c, 9)))
    vv, mm = v[:i + 1], m[:i + 1]
    o = np.argsort(vv)
    return np.array([np.interp(x, vv[o], mm[o]) for x in MAGS])


def mono(m, v, c):
    """isochrone order (as written): mass reversals after the turnoff and their size; points within 0.5 mag of the TO"""
    i = int(np.argmin(np.where(m < 1.2, c, 9)))
    d = np.diff(m)
    rev = d < 0
    tip = int(np.argmin(v))
    post = slice(i, tip)
    nrev = int(rev[post].sum()); size = float(-d[post][rev[post]].min()) if nrev else 0.0
    span = float(m[tip] - m[i])
    near = int(((v > v[i] - 0.5) & (v < v[i] + 0.5) & (np.arange(len(v)) <= tip)).sum())
    return nrev, size, span, near


out = ["M30, 17 sets, Ying's colours: (1) MS/turnoff mass at fixed M606, W - Ying (Msun, median and 16-84 %)"]
for age in (12.0, 16.0):
    dm, mw, my = [], [], []
    for r in runs:
        v = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
        bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'],2):+.2f}_afe{round(v['alphafe'],2):+.2f}.npz")
        ym, yv, yc = y_block(h5, r, age)
        d = w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{r}/isos/isochrones_example.txt", age)
        wm, wv, wc = mags(d, bc)
        a, b = ms_mass(wm, wv, wc), ms_mass(ym, yv, yc)
        dm.append(a - b)
        mw.append(mono(wm, np.asarray(wv), np.asarray(wc))); my.append(mono(ym, yv, yc))
    dm = np.array(dm)
    out.append(f"  {age:4.0f} Gyr: " + "  ".join(f"M606 {x}: {np.median(dm[:, k]):+.5f} ({np.percentile(dm[:, k], 16):+.4f}..{np.percentile(dm[:, k], 84):+.4f})"
                                         for k, x in enumerate(MAGS)))
    span = lambda q: np.median(q[:, 0] - q[:, 2])                 # TO window 3.4-4.2 and lower-MS 4.8-5.25 mass spans
    out.append(f"           mass span TO window (3.4-4.2): W {np.median(np.array([0]))*0:+.0f}" if False else
               f"           relative change W/Ying - 1 of the mass span: TO window 3.4-4.2 "
               f"{np.median((dm[:, 0] - dm[:, 2]) / 1):+.5f} Msun on a span of ~0.025; lower MS 4.8-5.25 {np.median(dm[:, 4] - dm[:, 5]):+.5f} on ~0.03")
    mw, my = np.array(mw), np.array(my)
    out.append(f"  (2) {age:4.0f} Gyr monotonicity after the TO (median over sets): W reversals {np.median(mw[:, 0]):.0f} "
               f"(largest {np.median(mw[:, 1]):.2e} Msun) on a TO->tip mass span {np.median(mw[:, 2]):.4f}, points within 0.5 mag "
               f"of the TO {np.median(mw[:, 3]):.0f} | Ying reversals {np.median(my[:, 0]):.0f} (largest {np.median(my[:, 1]):.2e}), "
               f"span {np.median(my[:, 2]):.4f}, points near TO {np.median(my[:, 3]):.0f}")
txt = "\n".join(out); open(f"{Z}/mass_at_mag.txt", "w").write(txt + "\n"); print(txt)
