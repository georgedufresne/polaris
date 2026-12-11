#!/usr/bin/env python3
"""A3 audit: what age does each fit give under independent distance / reddening constraints?
Production rule (posterior.weigh of the frozen GC code): rows inside the box and below the run's age limit, KS <=
null mean + 3 sd, weight = null KDE density, best cell per (run, age).  Variants:
  box        : production (check: must reproduce posterior_summary.csv)
  mu0+-W     : only cells with |mu - R E - mu0_BV21| <= W (implied true modulus from the cell's own E)
  lit        : only cells with |mu - mu606_lit| <= W and |E - E68_lit| <= WE, where mu606_lit = mu0_BV21 + A606 E(B-V)_lit,
               E68_lit = 1.025 E(B-V)_lit, E(B-V)_lit = Harris 2010 (and SFD x0.86 as the alternative)
  gauss      : all passing cells, weight = KDE density x N(mu - R E; mu0_BV21, s), s = 0.04; best (run, age) cell by
               the product (soft version of mu0+-W)
Ages: weighted mean +- sd of the weighted (run, age) rows.  Read-only on the fits.
    distance_prior_test_v2.py [LABEL ...]"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
Y8 = f"{S}/ying8_W14v7/fits"
A606, E68 = 2.885, 1.025
R = A606 / E68
# BV21 mean distance (kpc, +, -), findis_tab.tex; Harris 2010 E(B-V); SFD E(B-V) (IRSA, previous run) x 0.86 (SF11)
LIT = {"M15": ((10.709, 0.096, 0.095), 0.10, 0.1093), "47Tuc": ((4.521, 0.031, 0.031), 0.04, 0.0324),
       "NGC4147": ((18.535, 0.214, 0.212), 0.02, 0.0257), "NGC5053": ((17.537, 0.235, 0.232), 0.01, 0.0174),
       "NGC5466": ((16.120, 0.164, 0.162), 0.00, 0.0171), "NGC6362": ((7.649, 0.067, 0.066), 0.09, 0.0751),
       "M55": ((5.348, 0.052, 0.051), 0.08, 0.1358), "M30": ((8.458, 0.090, 0.089), 0.03, 0.0514)}
TL = f"{S}/tuc_final_mc/tuc_age_limits_d4mc.json"
FITS = {  # label: (cluster, dir, posterior, age-limit json, box (mu, E))
    "M15_DSEP4_yingbox": ("M15", f"{S}/m15_final_mc_refined", "posterior_strict_yingbox", f"{S}/m15_final_mc/m15_age_limits_d4mc.json", ((15.3, 15.6), (0.08, 0.12))),
    "M15_DSEP4_grid": ("M15", f"{S}/m15_final_mc_refined", "posterior_strict", f"{S}/m15_final_mc/m15_age_limits_d4mc.json", ((15.3, 15.6), (0.0, 0.12))),
    "M15_W_yingbox": ("M15", f"{S}/m15_final_W14v7_1000_refined", "posterior_strict_yingbox", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", ((15.3, 15.6), (0.08, 0.12))),
    "M15_W_grid": ("M15", f"{S}/m15_final_W14v7_1000_refined", "posterior_strict", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", ((15.15, 15.6), (0.0, 0.12))),
    "M15_yingiso": ("M15", f"{S}/m15_final_yingiso_refined", "posterior_strict", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json", ((15.3, 15.6), (0.0, 0.12))),
    "47Tuc_DSEP4_D17": ("47Tuc", f"{S}/tuc_final_mc_refined", "posterior_strict_D17", TL, ((13.15, 13.45), (0.0, 0.05))),
    "47Tuc_DSEP4_grid": ("47Tuc", f"{S}/tuc_final_mc_refined", "posterior_strict", TL, ((13.15, 13.55), (0.0, 0.05))),
    "47Tuc_W_D17": ("47Tuc", f"{S}/tuc_final_W14v7_refined", "posterior_strict_D17", f"{S}/tuc_final_W14v7/tuc_age_limits_W14v7.json", ((13.15, 13.45), (0.0, 0.05))),
    "47Tuc_W_grid": ("47Tuc", f"{S}/tuc_final_W14v7_refined", "posterior_strict", f"{S}/tuc_final_W14v7/tuc_age_limits_W14v7.json", ((13.15, 13.55), (0.0, 0.05))),
    "NGC4147_W": ("NGC4147", f"{Y8}/NGC4147_refined", "posterior_strict", f"{Y8}/NGC4147/age_limits.json", ((16.2, 16.5), (0.0, 0.03))),
    "NGC4147_yingiso": ("NGC4147", f"{Y8}/NGC4147_yingiso_refined", "posterior_strict", f"{Y8}/NGC4147_yingiso/age_limits.json", ((16.2, 16.5), (0.0, 0.03))),
    "NGC5053_W": ("NGC5053", f"{Y8}/NGC5053_refined", "posterior_strict", f"{Y8}/NGC5053/age_limits.json", ((16.1, 16.4), (0.0, 0.03))),
    "NGC5466_W": ("NGC5466", f"{Y8}/NGC5466_refined", "posterior_strict", f"{Y8}/NGC5466/age_limits.json", ((15.95, 16.25), (0.0, 0.03))),
    "NGC6362_W": ("NGC6362", f"{Y8}/NGC6362_refined", "posterior_strict", f"{Y8}/NGC6362/age_limits.json", ((14.4, 14.8), (0.05, 0.10))),
    "M55_W": ("M55", f"{Y8}/M55_refined", "posterior_strict", f"{Y8}/M55/age_limits.json", ((13.8, 14.1), (0.08, 0.15))),
    "M30_W": ("M30", f"{Y8}/M30_refined", "posterior_strict", f"{Y8}/M30/age_limits.json", ((14.6, 14.9), (0.0, 0.10))),
}


def mu0_of(d):
    dist, ep, em = d
    return 5 * np.log10(dist * 1e3) - 5, 5 / np.log(10) * 0.5 * (ep + em) / dist


def describe(w, tag):
    if w is None or w.empty:
        return f"   {tag:34s}: no cell passes"
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum()
    a = w.age_gyr.values
    m = np.sum(p * a)
    sd = np.sqrt(np.sum(p * (a - m) ** 2))
    mu, e = w.distance_modulus.values, w.extinction_ebv.values
    return (f"   {tag:34s}: age {m:6.2f} +- {sd:4.2f}  ({len(w):5d} rows, {w.simulation_id.nunique():4d} runs)  mu "
            f"{np.sum(p * mu):.3f} E {np.sum(p * e):.4f} mu0 {np.sum(p * (mu - R * e)):.3f}; min KS {w.ks_statistic.min():.4f}")


def gauss(rows, boot, lim, mu0, s):
    df = rows[rows.ks_statistic <= lim].copy()
    df["dens"] = gaussian_kde(boot, bw_method="scott")(df.ks_statistic.values)
    df["prod"] = df.dens * np.exp(-0.5 * ((df.distance_modulus - R * df.extinction_ebv - mu0) / s) ** 2)
    df = df.loc[df.groupby(["simulation_id", "age_gyr"])["prod"].idxmax()]
    df["P_KS_normalized"] = df["prod"] / df["prod"].sum()
    return df


labels = sys.argv[1:] or list(FITS)
for label in labels:
    cl, d, post, limf, ((m0, m1), (e0, e1)) = FITS[label]
    rows = pd.read_csv(f"{d}/combined_2d_ks_results.csv",
                       usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    lim_age = {int(k): v for k, v in json.load(open(limf)).items()}
    n0 = len(rows)
    rows = rows[rows.age_gyr < rows.simulation_id.map(lim_age) - 1e-6]
    rows = rows[(rows.distance_modulus >= m0 - 1e-6) & (rows.distance_modulus <= m1 + 1e-6)
                & (rows.extinction_ebv >= e0 - 1e-6) & (rows.extinction_ebv <= e1 + 1e-6)]
    boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    lim = boot.mean() + 3 * boot.std()
    mu0, smu0 = mu0_of(LIT[cl][0])
    ebv_h, sfd = LIT[cl][1], LIT[cl][2]
    summ = pd.read_csv(f"{d}/{post}/posterior_summary.csv").set_index("parameter")
    print(f"== {label}: {d.split('scmd_tb/')[1]}; box mu {m0}-{m1} E {e0}-{e1}; rows {n0} -> {len(rows)}; null "
          f"{boot.mean():.4f} +- {boot.std():.4f}, cut {lim:.4f}; BV21 mu0 {mu0:.3f} +- {smu0:.3f}")
    print(f"   production {post}: age {summ.loc['age', 'mean']:.2f} +- {summ.loc['age', 'std']:.2f}")
    mu0c = rows.distance_modulus - R * rows.extinction_ebv
    print(describe(P.weigh(rows, boot, lim), "box (reproduction)"))
    for W in (0.05, 0.03):
        print(describe(P.weigh(rows[(mu0c - mu0).abs() <= W], boot, lim), f"|mu0 - BV21| <= {W:.2f}"))
    for tag, ebv_lit in (("Harris", ebv_h), ("SFDx0.86", 0.86 * sfd)):
        e68 = E68 * ebv_lit
        mu606 = mu0 + A606 * ebv_lit
        k = ((rows.distance_modulus - mu606).abs() <= 0.05) & ((rows.extinction_ebv - e68).abs() <= 0.015)
        print(describe(P.weigh(rows[k], boot, lim),
                       f"lit {tag}: mu {mu606:.3f}+-0.05 E {e68:.3f}+-0.015"))
    print(describe(gauss(rows, boot, lim, mu0, 0.04), "gauss prior mu0 BV21 s=0.04"))
