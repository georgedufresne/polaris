#!/usr/bin/env python3
"""Can any of M. Ying's NGC 5053 result files give his published 2D-KS numbers (13.14 +- 0.54 Gyr, [Fe/H] -2.31 +- 0.11,
mu 16.25 +- 0.04, E 0.01 +- 0.01)? Applies the Gaussian-in-statistic rule (which reproduces his M30, M55, NGC 4147,
NGC 5466 numbers from their 2D-KS files) with several widths, relative widths and a uniform best-fraction cut to
(a) NGC5053_chi2_2dKS.csv, (b) NGC5053_chi2_simple_iso.csv (fiducial-line fit), and (c) the 2D-KS file restricted to
metal-poor sets. [Fe/H] per run from his Zenodo var table.   ngc5053_alternatives.py > ngc5053_alternatives.txt"""
import h5py
import numpy as np
import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/NGC5053/utiles"
h = h5py.File("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/NGC5053/NGC5053_MC_iso.h5", "r")


def feh_map(runs):
    out = {}
    for r in runs:
        if f"{r}" in h:
            v = h[f"{r}/var/block0_values"][0]
            out[r] = (v[0], v[2], v[20])   # FeH, alphafe, cocoef
    return out


def show(d, name, w):
    w = np.asarray(w, float)
    w = w / w.sum()
    r = []
    for k in ("age", "FeH", "dm", "red"):
        m = np.nansum(w * d[k])
        s = np.sqrt(np.nansum(w * (d[k] - m) ** 2))
        r.append(f"{k} {m:.3f}+-{s:.3f}")
    print(f"   {name:30s} " + "  ".join(r) + f"  n_eff {1 / np.sum(w ** 2):.0f}  w(cocoef>=1) {np.sum(w * (d.coco >= 1)):.2f}")


for fn in ("NGC5053_chi2_2dKS.csv", "NGC5053_chi2_simple_iso.csv"):
    d = pd.read_csv(f"{C}/{fn}")
    d = d[d.chi2 < (1 if "2dKS" in fn else 1e9)].copy()
    d["age"] = d.age / 1000
    fm = feh_map(d.mc_num.unique())
    d["FeH"] = d.mc_num.map(lambda r: fm.get(r, (np.nan,) * 3)[0])
    d["coco"] = d.mc_num.map(lambda r: fm.get(r, (np.nan,) * 3)[2])
    best = d.chi2.min()
    print(f"== {fn}: {len(d)} cells, {d.mc_num.nunique()} runs, best {best:.5f}")
    for s in (0.002, 0.003, 0.005, 0.01):
        show(d, f"Gaussian sigma {s}", np.exp(-0.5 * ((d.chi2 - best) / s) ** 2))
    for f in (0.1, 0.25, 0.5, 1.0):
        show(d, f"Gaussian sigma {f} x best", np.exp(-0.5 * ((d.chi2 - best) / (f * best)) ** 2))
    for q in (1.2, 1.5, 2.0):
        show(d, f"uniform stat <= {q} x best", (d.chi2 <= q * best).astype(float))
    if "2dKS" in fn:
        for lim in (-2.25, -2.35):
            m = d.FeH < lim
            dd = d[m]
            show(dd, f"sigma 0.003, FeH < {lim}", np.exp(-0.5 * ((dd.chi2 - best) / 0.003) ** 2))
