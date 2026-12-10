#!/usr/bin/env python3
"""A3 audit: are cells near the literature values actually KS-evaluated?  Stage 2 keeps only the KDE-best cells per
(run, age) and the KS refinement only refines around them, so a restricted posterior can be empty because the cells
were never scored, not because they fit badly.  For each fit: rows / (run, age) units / min KS inside
(a) |mu - R E - mu0_BV21| <= 0.05 and (b) |mu - mu606_lit| <= 0.05 & |E - E68_lit| <= 0.015 (Harris), vs. the whole box,
and the share of all scored (run, age) units that have at least one scored cell in the window.  Read-only.
    window_coverage.py LABEL [LABEL ...]   (labels as in distance_prior_test_v2.py)"""
import json
import sys

import numpy as np
import pandas as pd

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
Y8 = f"{S}/ying8_W14v7/fits"
A606, E68 = 2.885, 1.025
R = A606 / E68
LIT = {"M15": (10.709, 0.10), "47Tuc": (4.521, 0.04), "NGC4147": (18.535, 0.02), "NGC5053": (17.537, 0.01),
       "NGC5466": (16.120, 0.00), "NGC6362": (7.649, 0.09), "M55": (5.348, 0.08), "M30": (8.458, 0.03)}
FITS = {"M15_DSEP4": ("M15", f"{S}/m15_final_mc_refined", f"{S}/m15_final_mc/m15_age_limits_d4mc.json"),
        "M15_W": ("M15", f"{S}/m15_final_W14v7_1000_refined", f"{S}/m15_final_W14v7_1000/m15_age_limits.json"),
        "M15_yingiso": ("M15", f"{S}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json"),
        "47Tuc_DSEP4": ("47Tuc", f"{S}/tuc_final_mc_refined", f"{S}/tuc_final_mc/tuc_age_limits_d4mc.json"),
        "47Tuc_W": ("47Tuc", f"{S}/tuc_final_W14v7_refined", f"{S}/tuc_final_W14v7/tuc_age_limits_W14v7.json"),
        **{f"{c}_W": (c, f"{Y8}/{c}_refined", f"{Y8}/{c}/age_limits.json") for c in ("NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30")},
        "NGC4147_yingiso": ("NGC4147", f"{Y8}/NGC4147_yingiso_refined", f"{Y8}/NGC4147_yingiso/age_limits.json")}
for label in sys.argv[1:]:
    cl, d, limf = FITS[label]
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv",
                    usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    lim = {int(k): v for k, v in json.load(open(limf)).items()}
    r = r[r.age_gyr < r.simulation_id.map(lim) - 1e-6]
    boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    cut = boot.mean() + 3 * boot.std()
    mu0 = 5 * np.log10(LIT[cl][0] * 1e3) - 5
    ebv = LIT[cl][1]
    mu606, e68 = mu0 + A606 * ebv, E68 * ebv
    units = r.groupby(["simulation_id", "age_gyr"]).ngroups
    print(f"== {label}: {len(r)} scored cells, {units} (run, age) units, {len(r) / units:.1f} cells/unit; "
          f"mu {r.distance_modulus.min():.2f}-{r.distance_modulus.max():.2f}, E {r.extinction_ebv.min():.3f}-"
          f"{r.extinction_ebv.max():.3f}; KS cut {cut:.4f}; min KS {r.ks_statistic.min():.4f}")
    for tag, k in (("mu0 BV21 +-0.05", (r.distance_modulus - R * r.extinction_ebv - mu0).abs() <= 0.05),
                   (f"lit mu {mu606:.3f} E {e68:.3f}", ((r.distance_modulus - mu606).abs() <= 0.05)
                    & ((r.extinction_ebv - e68).abs() <= 0.015))):
        s = r[k]
        nu = s.groupby(["simulation_id", "age_gyr"]).ngroups if len(s) else 0
        print(f"   {tag:28s}: {len(s):7d} cells in {nu:6d} units ({nu / units:5.1%} of units); min KS "
              f"{s.ks_statistic.min() if len(s) else np.nan:.4f}; passing cells {int((s.ks_statistic <= cut).sum())}")
        if len(s):
            g = s.assign(ab=np.floor(s.age_gyr)).groupby("ab").ks_statistic.min()
            ga = r.assign(ab=np.floor(r.age_gyr)).groupby("ab").ks_statistic.min()
            print("      min KS by age (window / whole box): " +
                  ", ".join(f"{int(a)}: {g.get(a, np.nan):.4f}/{ga[a]:.4f}" for a in ga.index))
