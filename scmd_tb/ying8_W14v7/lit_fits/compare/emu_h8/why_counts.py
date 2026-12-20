#!/usr/bin/env python3
"""Why the age head moves the M30 age (2026-12-19/20; user: "explain what happened, why it works"): the post-turnoff to
upper-main-sequence star-count ratio of the isochrones, which the 2D KS of an sCMD is sensitive to.
  R = N(post-TO: EEP 454 up to log L = 1.5) / N(upper MS: EEP 314-454), with N = integral of the fit's mass function
      dN/dm ~ m^-0.8 (setup imf_slope) over the segment's mass span: N ~ m_hi^0.2 - m_lo^0.2.
Isochrones (same 8 M30 sets as ks_vs_age_v8, 12 and 16 Gyr):
  W v7 production (interim flow + age head v7, our Z)    gc_v7/iso_m30w1000
  W, age head v8 (same flow, head only changed, our Z)   agehead_v8/iso_h8 (bottomfix)
  W ext + v8 at Ying's Z                                 gc_v8/iso_m30w1000
  H + v8 at Ying's Z (same masses as the line above)     gc_h8/iso_m30w1000
  DSEP4 real tracks at Ying's Z (pyeep isochrones; fine at 12 Gyr, unreliable above 14)   ying8_d4mc/M30_fine/iso
    why_counts.py -> why_counts.txt
CAVEAT: the DSEP4 (pyeep) isochrones number EEPs differently below the turnoff, so R / R_DSEP4 is not meaningful;
only the W-scale comparisons and the post-TO mass span are."""
import os
import numpy as np, pandas as pd
A = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/agehead_v8"
E = "/dartfs-hpc/scratch/f007058/emul_W14"
SRC = [("W v7 (our Z)", f"{E}/gc_v7/iso_m30w1000/{{r}}/isos/isochrones_example.txt"),
       ("W head v8 (our Z)", f"{A}/iso_h8/{{r}}/isos/isochrones_bottomfix.txt"),
       ("W ext+v8 (Ying Z)", f"{E}/gc_v8/iso_m30w1000/{{r}}/isos/isochrones_example.txt"),
       ("H+v8 (Ying Z)", f"{E}/gc_h8/iso_m30w1000/{{r}}/isos/isochrones_example.txt"),
       ("DSEP4 tracks (Ying Z)", "/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/iso/{r}/isos/isochrones_example.txt")]
RUNS = [20814, 20273, 20201, 20203, 20228, 20299, 20934, 21125]


def ratio(b):
    e, m, L = b[:, 0], b[:, 2], b[:, 7]
    up = (e >= 314) & (e < 454)
    post = (e >= 454) & (L <= 1.5)
    if up.sum() < 2 or post.sum() < 2:
        return np.nan, np.nan
    n = lambda s: m[s].max() ** 0.2 - m[s].min() ** 0.2
    return n(post) / n(up), m[post].max() - m[post].min()


rows = []
for r in RUNS:
    for lab, t in SRC:
        f = t.format(r=r)
        if not os.path.exists(f):
            continue
        a = pd.read_csv(f, sep=r"\s+", comment="#", header=None, usecols=[0, 1, 2, 7]).values
        a = np.column_stack([a[:, 0], a[:, 1], a[:, 2], np.zeros(len(a)), np.zeros(len(a)), np.zeros(len(a)), np.zeros(len(a)), a[:, 3]])
        for age in (12.0, 16.0):
            b = a[np.isclose(a[:, 1], age * 1e9, rtol=1e-4)]
            R, span = ratio(b)
            rows.append(dict(run=r, model=lab, age=age, R=R, span=span))
d = pd.DataFrame(rows)
out = ["Post-turnoff / upper-MS count ratio R (mass function m^-0.8) and the post-TO mass span (Msun), 8 M30 sets",
       "relative to the real DSEP4 tracks of the same set (Ying's Z; at 16 Gyr the pyeep DSEP4 isochrones are unreliable)"]
for age in (12.0, 16.0):
    x = d[d.age == age].pivot(index="run", columns="model", values="R")
    s = d[d.age == age].pivot(index="run", columns="model", values="span")
    ref = x["DSEP4 tracks (Ying Z)"]
    out.append(f"\n{age:.0f} Gyr: median over sets of R / R(DSEP4) - 1, and the median post-TO mass span")
    for lab, _ in SRC:
        if lab in x:
            out.append(f"  {lab:24s} R/R_DSEP4 - 1 = {np.nanmedian(x[lab] / ref - 1):+7.1%}   span {np.nanmedian(s[lab]) * 1e3:6.2f} mMsun   (R median {np.nanmedian(x[lab]):.4f})")
    out.append(f"  v7 -> v8 (same flow, our Z): R changes by {np.nanmedian(x['W head v8 (our Z)'] / x['W v7 (our Z)'] - 1):+.1%}")
txt = "\n".join(out); print(txt)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "why_counts.txt"), "w").write(txt + "\n")
