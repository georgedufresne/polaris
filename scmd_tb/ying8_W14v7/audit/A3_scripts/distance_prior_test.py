#!/usr/bin/env python3
"""A3 audit: what age does each fit give if its cells are restricted to the Baumgardt & Vasiliev (2021) true modulus
(|mu - R E - mu0_BV21| <= W) and, optionally, the literature reddening (|E - E68_lit| <= WE)?
Same rule as the strict posterior (posterior.weigh: KS <= null mean + 3 sd, weight = null KDE density, best cell per
(run, age) taken AFTER the restriction), same age limits as the production statistics (ying8: age_limits.json).
Ages: weighted mean and sd of the per-(run, age) rows (unbinned).  Read-only on the fits.
    distance_prior_test.py LABEL [W WE]"""
import json
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_grid_d4/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
Y8 = f"{S}/ying8_W14v7/fits"
R = 2.815                      # A606 / E68 (MIST, CCM89 Rv 3.1)
E68_PER_EBV = 1.025
MU0 = {"M15": 15.149, "47Tuc": 13.276, "NGC4147": 16.340, "NGC5053": 16.220, "NGC5466": 16.037, "NGC6362": 14.418,
       "M55": 13.641}
EBV = {"M15": 0.10, "47Tuc": 0.04, "NGC4147": 0.02, "NGC5053": 0.01, "NGC5466": 0.00, "NGC6362": 0.09, "M55": 0.08}
FITS = {  # label: (cluster, dir, age-limit json or None, box (mu, E))
    "M15_DSEP4_yingbox": ("M15", f"{S}/m15_final_mc_refined", None, ((15.3, 15.6), (0.08, 0.12))),
    "M15_DSEP4_grid": ("M15", f"{S}/m15_final_mc_refined", None, ((15.3, 15.6), (0.0, 0.12))),
    "M15_W_yingbox": ("M15", f"{S}/m15_final_W14v7_1000_refined", None, ((15.3, 15.6), (0.08, 0.12))),
    "M15_W_grid": ("M15", f"{S}/m15_final_W14v7_1000_refined", None, ((15.15, 15.6), (0.0, 0.12))),
    "M15_yingiso": ("M15", f"{S}/m15_final_yingiso_refined", None, ((15.3, 15.6), (0.0, 0.12))),
    "47Tuc_DSEP4_D17": ("47Tuc", f"{S}/tuc_final_mc_refined", None, ((13.15, 13.45), (0.0, 0.05))),
    "47Tuc_W_D17": ("47Tuc", f"{S}/tuc_final_W14v7_refined", None, ((13.15, 13.45), (0.0, 0.05))),
    "NGC4147_W": ("NGC4147", f"{Y8}/NGC4147_refined", f"{Y8}/NGC4147/age_limits.json", ((16.2, 16.5), (0.0, 0.03))),
    "NGC4147_yingiso": ("NGC4147", f"{Y8}/NGC4147_yingiso_refined", f"{Y8}/NGC4147_yingiso/age_limits.json",
                        ((16.2, 16.5), (0.0, 0.03))),
    "NGC5053_W": ("NGC5053", f"{Y8}/NGC5053_refined", f"{Y8}/NGC5053/age_limits.json", ((16.1, 16.4), (0.0, 0.03))),
    "NGC5466_W": ("NGC5466", f"{Y8}/NGC5466_refined", f"{Y8}/NGC5466/age_limits.json", ((15.95, 16.25), (0.0, 0.03))),
    "NGC6362_W": ("NGC6362", f"{Y8}/NGC6362_refined", f"{Y8}/NGC6362/age_limits.json", ((14.4, 14.8), (0.05, 0.10))),
    "M55_W": ("M55", f"{Y8}/M55_refined", f"{Y8}/M55/age_limits.json", ((13.8, 14.1), (0.08, 0.15))),
}


def summarize(rows, boot):
    lim = boot.mean() + 3 * boot.std()
    w = P.weigh(rows, boot, lim)
    if w.empty:
        return "no cell passes", None
    p = w.P_KS_normalized.values
    a = w.age_gyr.values
    m = np.sum(p * a)
    sd = np.sqrt(np.sum(p * (a - m) ** 2))
    mu0 = w.distance_modulus.values - R * w.extinction_ebv.values
    return (f"age {m:6.2f} +- {sd:4.2f}  ({len(w):5d} rows, {w.simulation_id.nunique():4d} runs; mu {np.sum(p * w.distance_modulus):.3f}"
            f" E {np.sum(p * w.extinction_ebv):.3f} mu0 {np.sum(p * mu0):.3f}; best KS in set {rows.ks_statistic.min():.4f})"), m


label = sys.argv[1]
W = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
WE = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02
cl, d, limf, ((m0, m1), (e0, e1)) = FITS[label]
rows = pd.read_csv(f"{d}/combined_2d_ks_results.csv",
                   usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
if limf:
    lim = {int(k): v for k, v in json.load(open(limf)).items()}
    rows = rows[rows.age_gyr < rows.simulation_id.map(lim) - 1e-6]
rows = rows[(rows.distance_modulus >= m0 - 1e-9) & (rows.distance_modulus <= m1 + 1e-9) & (rows.extinction_ebv >= e0 - 1e-9)
            & (rows.extinction_ebv <= e1 + 1e-9)]
boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
mu0 = rows.distance_modulus - R * rows.extinction_ebv
e68 = E68_PER_EBV * EBV[cl]
print(f"{label}: box mu {m0}-{m1}, E {e0}-{e1}; BV21 mu0 {MU0[cl]:.3f}; lit E68 {e68:.3f}; null {boot.mean():.4f} +- {boot.std():.4f}")
print(f"   box only                     : {summarize(rows, boot)[0]}")
for w_ in (W, 0.03):
    k = (mu0 - MU0[cl]).abs() <= w_
    print(f"   |mu0 - BV21| <= {w_:.2f}          : {summarize(rows[k], boot)[0]}")
k = ((mu0 - MU0[cl]).abs() <= W) & ((rows.extinction_ebv - e68).abs() <= WE)
print(f"   + |E - E68_lit| <= {WE:.3f}      : {summarize(rows[k], boot)[0]}")
