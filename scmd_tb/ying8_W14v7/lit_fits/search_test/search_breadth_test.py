#!/usr/bin/env python3
"""Is the (mu, E) search too free? Same posterior rule (frozen posterior.weigh: KS <= null mean + 3 sd, null-KDE weights,
best cell per (run, age)), same null, cut, runs, age limits and box; only the set of scored (mu, E) cells changes:
  og       the original grid search: stage-3 rows only (stage 2 keeps 12 cells per (run, age) on the 0.01 E nodes),
           <unrefined dir>/combined_2d_ks_results.csv
  coarseE  the refined rows restricted to the 0.01 E nodes (the refinement's extra mu/E cells on the coarse nodes only)
  prod     the refined rows (8-neighbour KS descent with E in 0.001 steps) = production
Prints per fit: age mean +- sd, runs with weight, best KS (z vs the null), fraction of (run, age) units passing,
weighted mu, E and implied mu0 = mu - 2.68 E.
    search_breadth_test.py FIT [FIT ...]     (FIT keys in CFG)"""
import json
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_grid_d4/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
Y = f"{B}/ying8_W14v7/fits"
COLS = ["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"]
# fit: (unrefined dir, refined dir, age limits, box (mu_lo, mu_hi, E_lo, E_hi) or None)
CFG = {f: (f"{Y}/{f}", f"{Y}/{f}_refined", f"{Y}/{f}/age_limits.json", None)
       for f in ("NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362", "M55", "M30")}
CFG.update({
    "M15_DSEP4": (f"{B}/m15_final_mc", f"{B}/m15_final_mc_refined", f"{B}/m15_final_mc/m15_age_limits_d4mc.json",
                  (15.3, 15.6, 0.08, 9)),
    "M15_W": (f"{B}/m15_final_W14v7_1000", f"{B}/m15_final_W14v7_1000_refined",
              f"{B}/m15_final_W14v7_1000/m15_age_limits.json", (15.3, 15.6, 0.08, 9)),
    "47Tuc_DSEP4": (f"{B}/tuc_final_mc", f"{B}/tuc_final_mc_refined", f"{B}/tuc_final_mc/tuc_age_limits_d4mc.json",
                    (13.15, 13.45, 0.0, 0.05)),
    "47Tuc_W": (f"{B}/tuc_final_W14v7", f"{B}/tuc_final_W14v7_refined", f"{B}/tuc_final_W14v7/tuc_age_limits_W14v7.json",
                (13.15, 13.45, 0.0, 0.05)),
})


def load(path, runs, lim, box):
    g = pd.read_csv(path, usecols=COLS)
    g = g[g.simulation_id.isin(runs)]
    g = g[g.age_gyr < g.simulation_id.map(lim) - 1e-6]
    if box:
        g = g[(g.distance_modulus >= box[0] - 1e-6) & (g.distance_modulus <= box[1] + 1e-6)
              & (g.extinction_ebv >= box[2] - 1e-6) & (g.extinction_ebv <= box[3] + 1e-6)]
    return g


def summary(g, boot, units):
    mu, sd = boot.mean(), boot.std()
    w = P.weigh(g, boot)
    best = g.ks_statistic.min()
    if w.empty:
        return f"no cell passes (best KS {best:.4f}, z {(best - mu) / sd:+.2f})"
    p = w.P_KS_normalized.values
    a = (p * w.age_gyr).sum()
    s = np.sqrt((p * (w.age_gyr - a) ** 2).sum())
    m = (p * w.distance_modulus).sum()
    e = (p * w.extinction_ebv).sum()
    passing = len(w) / units
    return (f"age {a:6.2f} +- {s:4.2f}  runs {w.simulation_id.nunique():4d}  best z {(best - mu) / sd:+5.2f}  "
            f"units passing {passing:5.1%}  mu {m:.3f}  E {e:.4f}  mu0 {m - 2.68 * e:.3f}")


for f in sys.argv[1:]:
    og, rf, limf, box = CFG[f]
    runs = set(int(x) for x in open(f"{rf}/runs.txt").read().split())
    lim = {int(k): v for k, v in json.load(open(limf)).items()}
    boot = pd.read_csv(f"{rf}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    prod = load(f"{rf}/combined_2d_ks_results.csv", runs, lim, box)
    units = prod.groupby(["simulation_id", "age_gyr"]).ngroups
    old = load(f"{og}/combined_2d_ks_results.csv", runs, lim, box)
    coarse = prod[np.isclose(prod.extinction_ebv * 100, np.round(prod.extinction_ebv * 100), atol=1e-6)]
    print(f"\n{f}  (null {boot.mean():.5f} +- {boot.std():.5f}; cells per (run, age): og {len(old) / units:.1f}, "
          f"coarseE {len(coarse) / units:.1f}, prod {len(prod) / units:.1f})", flush=True)
    for lab, g in (("og     ", old), ("coarseE", coarse), ("prod   ", prod)):
        print(f"  {lab} {summary(g, boot, units)}", flush=True)
