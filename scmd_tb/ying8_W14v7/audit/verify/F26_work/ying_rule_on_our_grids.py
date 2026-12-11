#!/usr/bin/env python3
"""F26 impact: apply Ying's relative rule (Gaussian weight in KS - KS_min over best (run, age) cells) to our refined
grids and compare with our strict/shifted posteriors. Box restrictions as in our reported variants."""
import json, sys
import numpy as np, pandas as pd
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = {"M15_W_yingbox": (f"{B}/m15_final_W14v7_1000_refined", (15.3, 15.6, 0.08, 9)),
        "M15_D4_yingbox": (f"{B}/m15_final_mc_refined", (15.3, 15.6, 0.08, 9)),
        "47Tuc_D4_D17": (f"{B}/tuc_final_mc_refined", (13.15, 13.45, 0.0, 0.05)),
        "47Tuc_W_D17": (f"{B}/tuc_final_W14v7_refined", (13.15, 13.45, 0.0, 0.05))}
for c in ["M30", "M55", "NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362"]:
    FITS[c] = (f"{B}/ying8_W14v7/fits/{c}_refined", None)
which = sys.argv[1:] or list(FITS)
for k in which:
    d, box = FITS[k]
    df = pd.read_csv(f"{d}/combined_2d_ks_results.csv",
                     usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    runs = set(int(x) for x in open(f"{d}/runs.txt").read().split())
    df = df[df.simulation_id.isin(runs)]
    if box:
        m0, m1, e0, e1 = box
        df = df[(df.distance_modulus >= m0 - 1e-9) & (df.distance_modulus <= m1 + 1e-9) &
                (df.extinction_ebv >= e0 - 1e-9) & (df.extinction_ebv <= e1 + 1e-9)]
    c = df.loc[df.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()]
    boot = json.load(open(f"{d}/bootstrap_summary.json"))
    best = c.ks_statistic.min(); nsd = boot["ks_std"]
    gap = (best - boot["ks_mean"]) / nsd
    out = [f"== {k}: {len(c)} (run,age) cells, best KS {best:.5f}, null {boot['ks_mean']:.5f} +- {nsd:.5f} "
           f"(best is {gap:+.1f} null sd from null mean)"]
    pa = c.groupby("age_gyr").ks_statistic.min()
    for s, lab in [(0.002, "s=0.002"), (0.003, "s=0.003"), (0.004, "s=0.004"), (nsd, "s=our null sd"),
                   (nsd / 2, "s=null sd/2")]:
        w = np.exp(-0.5 * ((c.ks_statistic - best) / s) ** 2); w = w / w.sum()
        r = []
        for q in ("age_gyr", "distance_modulus", "extinction_ebv"):
            m = np.sum(w * c[q]); sd = np.sqrt(np.sum(w * (c[q] - m) ** 2)); r.append(f"{q[:3]} {m:.3f}+-{sd:.3f}")
        out.append(f"   {lab:15s} ({s:.4f}) " + "  ".join(r) + f"  n_eff {1/np.sum(w**2):.0f}  runs>1%w "
                   f"{(c.assign(w=w).groupby('simulation_id').w.sum() > 0.01).sum()}")
    # fraction of cells within 1 null sd of best
    out.append(f"   cells within 1 our-null-sd of best: {(c.ks_statistic <= best + nsd).sum()}; "
               f"within mean+3sd (strict cut): {(c.ks_statistic <= boot['ks_mean'] + 3*nsd).sum()}")
    print("\n".join(out), flush=True)
