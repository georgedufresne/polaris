#!/usr/bin/env python3
"""Why the literature-prior age depends on the cut k on the real grids (STATS.md sect. 3.5): share of the prior-variant
weight per z band, the age of each band, and the null's tail shape (KDE density ratios vs a Gaussian).
    cut_sensitivity.py FIT [FIT ...]   (production grids)  -> stdout, tests_stat/cut_sensitivity.json"""
import json
import sys

import numpy as np
import pandas as pd

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
sys.path.insert(0, L)
import posterior_lit as PL  # noqa: E402

out = {}
for fit in sys.argv[1:]:
    sp = PL.SPEC[fit]
    G = sp["prod_dir"]
    lim = {int(k): v for k, v in json.load(open(sp["prod_lim"])).items()}
    rows = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
    rows = rows[rows.age_gyr < rows.simulation_id.map(lim) - 1e-6]
    rl = set(int(x) for x in open(f"{G}/runs.txt").read().split())
    rows = rows[rows.simulation_id.isin(rl)]
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values
    m0, s0 = boot.mean(), boot.std()
    kern = PL.Kernel(boot)
    pr = PL.prior_of(sp["cluster"])
    zq = np.array([0, 1, 2, 3, 4, 5])
    dens = kern(m0 + zq * s0)
    gauss = np.exp(-0.5 * zq ** 2) / np.exp(0)
    res = dict(null_skew=float(((boot - m0) ** 3).mean() / s0 ** 3),
               null_quantiles_z={q: float((np.percentile(boot, q) - m0) / s0) for q in (50, 84, 97.7, 99.87, 99.99)},
               kde_density_rel_z0={int(z): float(d / dens[0]) for z, d in zip(zq, dens)},
               gauss_rel_z0={int(z): float(g) for z, g in zip(zq, gauss)})
    for k in (2.0, 3.0, 4.0, 5.0):
        w = PL.variant(rows, kern, m0, s0, pr, k=k, mode="prior")
        z = (w.ks_statistic - m0) / s0
        p = w.P_KS_normalized.values
        bands = {}
        for lo, hi in ((-9, 1), (1, 2), (2, 3), (3, 4), (4, 5)):
            m = (z > lo) & (z <= hi)
            if m.any():
                bands[f"{lo}..{hi}"] = dict(weight=float(p[m].sum()), cells=int(m.sum()),
                                            age=float(np.sum(p[m] * w.age_gyr[m]) / p[m].sum()))
        res[f"k{k:g}"] = dict(age=float(np.sum(p * w.age_gyr)), cells=int(len(w)), bands=bands)
    out[fit] = res
    print(f"== {fit}: null skew {res['null_skew']:.2f}; null quantiles (z) {res['null_quantiles_z']}")
    print("   KDE density / density at z=0:", {k: round(v, 4) for k, v in res["kde_density_rel_z0"].items()},
          " Gaussian:", {k: round(v, 4) for k, v in res["gauss_rel_z0"].items()})
    for k in (2.0, 3.0, 4.0, 5.0):
        r = res[f"k{k:g}"]
        print(f"   k={k:g}: age {r['age']:.2f} ({r['cells']} cells); bands " + "; ".join(
            f"z {b}: w {v['weight']:.3f}, {v['cells']} cells, age {v['age']:.2f}" for b, v in r["bands"].items()))
json.dump(out, open(f"{L}/tests_stat/cut_sensitivity.json", "w"), indent=1)
