#!/usr/bin/env python3
"""Which piece of Ying's recipe moves the M30 age: his box and his 16 Gyr age cap applied one at a time to M30_W8.

2026-12-26 (user: "how did we trim down the range with martin exactly ... his colors, then his box, then capped age at 16
then used the p99"). M30_W8 = W ext + age head v8, Ying's Z, MIST colours, literature grid (mu606 14.33-15.19, E 0-0.10),
ages 8-17, KS at the 95th percentile; its grid contains his box. Posterior-only, as compare/bounds/bounds_scan.py: the
fit's stored refined cells and its own 10,000-draw null, the strict rule (posterior_lit.variant mode "flat": best (mu, E)
cell per (set, age) inside the bounds, 3-sd cut, null-KDE weight). Colours and the 99th percentile need new grids
(M30_W8S / M30_VCBOX / M30_VCBOX99), so they are quoted from those fits, not recomputed here.
    recipe_steps.py   -> recipe_steps.txt next to this script
"""
import os, sys
import numpy as np, pandas as pd
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; sys.path.insert(0, LF)
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
C = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
BOX_MU, BOX_E = (14.60, 14.90), (0.0, 0.10)   # his global_var.py box for M30 (= the production M30 grid)

V = f"{LF}/fits/M30_W8_refined"
x = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=C)
null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values
K, m0, s0 = PL.Kernel(null), null.mean(), null.std()
inbox = (x.distance_modulus.between(BOX_MU[0] - 1e-6, BOX_MU[1] + 1e-6) & x.extinction_ebv.between(BOX_E[0] - 1e-6, BOX_E[1] + 1e-6)).values


def post(m):
    w = PL.variant(x[m], K, m0, s0, None, mode="flat")
    if w.empty:
        return "nothing passes the cut"
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = np.sum(p * w.age_gyr); sd = np.sqrt(np.sum(p * (w.age_gyr - a) ** 2))
    top = x.age_gyr[m].max()
    return (f"{a:5.2f} +- {sd:.2f} Gyr; within 0.5 Gyr of the top age {p[w.age_gyr.values >= top - 0.5 - 1e-6].sum():4.0%}; "
            f"mu606 {np.sum(p * w.distance_modulus):.3f}, E {np.sum(p * w.extinction_ebv):.3f}; {w.simulation_id.nunique()} sets")


out = [f"M30_W8 (MIST colours, KS 95th): {x.simulation_id.nunique()} sets, ages {x.age_gyr.min():.1f}-{x.age_gyr.max():.1f}, "
       f"mu606 {x.distance_modulus.min():.2f}-{x.distance_modulus.max():.2f}; null {m0:.4f} +- {s0:.4f}"]
for lab, m in (("literature grid, ages to 17 (= M30_W8)", np.ones(len(x), bool)),
               ("literature grid, ages to 16 (his cap only)", (x.age_gyr <= 16.0 + 1e-6).values),
               ("his box, ages to 17 (his box only)", inbox),
               ("his box, ages to 16 (box + cap)", inbox & (x.age_gyr <= 16.0 + 1e-6).values)):
    out.append(f"  {lab:44s} {post(m)}")
txt = "\n".join(out); open(f"{HERE}/recipe_steps.txt", "w").write(txt + "\n"); print(txt)
