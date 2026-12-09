#!/usr/bin/env python3
"""A3 audit (distance / reddening): for every fit, the prior box, the posterior mu and E, the share of the posterior
weight on the box edges, the best cells, and the implied true modulus mu0 = mu - R E, compared with Baumgardt &
Vasiliev (2021) distances and Harris (2010) / SFD reddenings converted to the apparent F606W modulus and
E(F606W-F814W).  Read-only on the fits.  Output: stdout (tee to A3_distance_reddening_data/fit_box_audit.txt)."""
import json
import os

import numpy as np
import pandas as pd

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
# extinction ratios (MIST BC tables, CCM89 Rv=3.1, turnoff Teff 6000-6500 K, per E(B-V)_nom = Av/3.1; see
# mist_ext_ratios.txt): A606 = 2.885, A814 = 1.861, E68 = 1.025.  Sensitivity: Sirianni+05 G2 2.809 / 0.984;
# SF11 (F99, per SFD E(B-V)) 2.471 / 0.945.
A606, E68 = 2.885, 1.025
R = A606 / E68           # mu0 = mu606 - R * E68  (2.815)

# literature: BV21 mean distance (kpc, +err, -err) [findis_tab.tex], Harris 2010 E(B-V), (m-M)V, SFD E(B-V) (IRSA)
LIT = {
    "M15": dict(d=(10.709, 0.096, 0.095), ebv_h=0.10, mmv_h=15.39, sfd=0.1093),
    "47Tuc": dict(d=(4.521, 0.031, 0.031), ebv_h=0.04, mmv_h=13.37, sfd=0.0324),
    "NGC4147": dict(d=(18.535, 0.214, 0.212), ebv_h=0.02, mmv_h=16.49, sfd=0.0257),
    "NGC5053": dict(d=(17.537, 0.235, 0.232), ebv_h=0.01, mmv_h=16.23, sfd=0.0174),
    "NGC5466": dict(d=(16.120, 0.164, 0.162), ebv_h=0.00, mmv_h=16.02, sfd=0.0171),
    "NGC6362": dict(d=(7.649, 0.067, 0.066), ebv_h=0.09, mmv_h=14.68, sfd=0.0751),
    "M55": dict(d=(5.348, 0.052, 0.051), ebv_h=0.08, mmv_h=13.89, sfd=0.1358),
    "M30": dict(d=(8.458, 0.090, 0.089), ebv_h=0.03, mmv_h=14.64, sfd=0.0514),
}
# Ying 2025 Table 4 boxes and Table 7 2D-KS results (mu, E)
YBOX = {"M15": ((15.3, 15.6), (0.08, 0.15)), "M30": ((14.6, 14.9), (0.0, 0.10)), "M55": ((13.8, 14.1), (0.08, 0.15)),
        "NGC4147": ((16.2, 16.5), (0.0, 0.03)), "NGC5053": ((16.1, 16.4), (0.0, 0.03)),
        "NGC5466": ((15.95, 16.25), (0.0, 0.03)), "47Tuc": ((13.15, 13.45), (0.0, 0.05)),
        "NGC6362": ((14.40, 14.80), (0.05, 0.10))}
YT7 = {"M15": (15.49, 0.03, 0.08, 0.01, 13.39), "M30": (14.81, 0.06, 0.03, 0.01, 12.57),
       "M55": (14.03, 0.05, 0.10, 0.01, 12.22), "NGC4147": (16.48, 0.03, 0.01, 0.01, 12.48),
       "NGC5053": (16.25, 0.04, 0.01, 0.01, 13.14), "NGC5466": (16.14, 0.06, 0.02, 0.01, 11.82),
       "47Tuc": (13.40, 0.05, 0.02, 0.01, 11.76), "NGC6362": (14.69, 0.06, 0.06, 0.01, 11.61)}


def mu0_of(d):
    dist, ep, em = d
    m = 5 * np.log10(dist * 1e3) - 5
    return m, 5 / np.log(10) * 0.5 * (ep + em) / dist


print("=" * 110)
print("1. Literature -> our convention (apparent F606W modulus mu606 = mu0 + A606 E(B-V); E68 = E(F606W-F814W))")
print(f"   A606/E(B-V) = {A606}, E68/E(B-V) = {E68} (MIST, CCM89 Rv 3.1);  R = A606/E68 = {R:.3f}")
print(f"{'cluster':8} {'BV21 kpc':>9} {'mu0':>7} {'+-':>5} | {'E_H':>5} {'E68_H':>6} {'mu606_H':>8} | {'E_SFD':>6} "
      f"{'E68_SFD':>7} {'mu606_SFD':>9} | {'(m-M)V_H':>8} {'mu0_H':>6} | {'Ying box mu':>13} {'E box':>11} | "
      f"{'Ying T7 mu':>10} {'E':>5} {'mu0_T7':>7} {'d(mu0)':>7}")
for cl, L in LIT.items():
    m0, s0 = mu0_of(L["d"])
    e68h, e68s = E68 * L["ebv_h"], 0.945 * L["sfd"]
    mu_h, mu_s = m0 + A606 * L["ebv_h"], m0 + 2.471 * L["sfd"]
    mu0_harris = L["mmv_h"] - 3.1 * L["ebv_h"]
    (b0, b1), (e0, e1) = YBOX[cl]
    t = YT7[cl]
    mu0_t7 = t[0] - R * t[2]
    print(f"{cl:8} {L['d'][0]:9.3f} {m0:7.3f} {s0:5.3f} | {L['ebv_h']:5.2f} {e68h:6.3f} {mu_h:8.3f} | {L['sfd']:6.4f} "
          f"{e68s:7.3f} {mu_s:9.3f} | {L['mmv_h']:8.2f} {mu0_harris:6.2f} | {b0:6.2f}-{b1:5.2f} {e0:5.2f}-{e1:4.2f} | "
          f"{t[0]:10.2f} {t[2]:5.2f} {mu0_t7:7.3f} {mu0_t7 - m0:+7.3f}")
print("   E68_SFD = 0.945 E(B-V)_SFD and A606 = 2.471 E(B-V)_SFD (Schlafly & Finkbeiner 2011 Table 6, Rv 3.1);"
      " mu0_H = Harris (m-M)V - 3.1 E(B-V); d(mu0) = Ying T7 implied mu0 - BV21 mu0")

FITS = [  # label, cluster, dir, posterior subdir, box (mu, E) the posterior uses
    ("M15 DSEP4 (Ying box)", "M15", "m15_final_mc_refined", "posterior_strict_yingbox", ((15.3, 15.6), (0.08, 0.12))),
    ("M15 DSEP4 (whole grid)", "M15", "m15_final_mc_refined", "posterior_strict", ((15.3, 15.6), (0.0, 0.12))),
    ("M15 W (Ying box)", "M15", "m15_final_W14v7_1000_refined", "posterior_strict_yingbox", ((15.3, 15.6), (0.08, 0.12))),
    ("M15 W (whole grid)", "M15", "m15_final_W14v7_1000_refined", "posterior_strict", ((15.15, 15.6), (0.0, 0.12))),
    ("M15 Ying iso", "M15", "m15_final_yingiso_refined", "posterior_strict", ((15.3, 15.6), (0.0, 0.12))),
    ("47Tuc DSEP4 (D17)", "47Tuc", "tuc_final_mc_refined", "posterior_strict_D17", ((13.15, 13.45), (0.0, 0.05))),
    ("47Tuc W (D17)", "47Tuc", "tuc_final_W14v7_refined", "posterior_strict_D17", ((13.15, 13.45), (0.0, 0.05))),
    ("NGC4147 W", "NGC4147", "ying8_W14v7/fits/NGC4147_refined", "posterior_strict", ((16.2, 16.5), (0.0, 0.03))),
    ("NGC4147 Ying iso", "NGC4147", "ying8_W14v7/fits/NGC4147_yingiso_refined", "posterior_strict",
     ((16.2, 16.5), (0.0, 0.03))),
    ("NGC5053 W", "NGC5053", "ying8_W14v7/fits/NGC5053_refined", "posterior_strict", ((16.1, 16.4), (0.0, 0.03))),
    ("NGC5466 W", "NGC5466", "ying8_W14v7/fits/NGC5466_refined", "posterior_strict", ((15.95, 16.25), (0.0, 0.03))),
    ("NGC6362 W", "NGC6362", "ying8_W14v7/fits/NGC6362_refined", "posterior_strict", ((14.4, 14.8), (0.05, 0.10))),
    ("M55 W", "M55", "ying8_W14v7/fits/M55_refined", "posterior_strict", ((13.8, 14.1), (0.08, 0.15))),
]

print()
print("=" * 110)
print("2. Posterior (strict) mu and E, weight on the box edges, implied mu0 = mu - R E, best cells")
rows_out = []
for label, cl, d, post, ((m_lo, m_hi), (e_lo, e_hi)) in FITS:
    summ = pd.read_csv(f"{S}/{d}/{post}/posterior_summary.csv").set_index("parameter")
    w = pd.read_csv(f"{S}/{d}/{post}/posterior_weights.csv",
                    usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized",
                             "ks_statistic"])
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum()
    mu, e = w.distance_modulus.values, w.extinction_ebv.values
    tol_m, tol_e = 0.0051, 0.00051
    f_mhi, f_mlo = p[mu >= m_hi - tol_m].sum(), p[mu <= m_lo + tol_m].sum()
    f_ehi, f_elo = p[e >= e_hi - tol_e].sum(), p[e <= e_lo + tol_e].sum()
    mu0 = mu - R * e
    mu0_mean = np.sum(p * mu0)
    mu0_sd = np.sqrt(np.sum(p * (mu0 - mu0_mean) ** 2))
    m0, s0 = mu0_of(LIT[cl]["d"])
    # weight-mean of mu and E by age band
    ages = w.age_gyr.values
    bands = [(0, 11.95), (11.95, 12.95), (12.95, 13.95), (13.95, 14.95), (14.95, 99)]
    band_txt = []
    for a0, a1 in bands:
        k = (ages >= a0) & (ages < a1)
        if p[k].sum() > 0.005:
            pk = p[k] / p[k].sum()
            band_txt.append(f"[{a0:.0f}-{min(a1, 17):.0f}) w{p[k].sum():.2f} mu{np.sum(pk * mu[k]):.3f} E{np.sum(pk * e[k]):.3f}"
                            f" mu0 {np.sum(pk * mu0[k]):.3f}")
    print(f"\n-- {label}: {d}/{post}  box mu {m_lo}-{m_hi}, E {e_lo}-{e_hi}; rows {len(w)}, runs {w.simulation_id.nunique()}")
    for par in ("age", "dm", "ebv"):
        r = summ.loc[par]
        print(f"   {par:4}: mean {r['mean']:.3f} sd {r['std']:.3f} median {r['median']:.3f} mode {r['mode']:.3f} "
              f"p16 {r['p16']:.3f} p84 {r['p84']:.3f}")
    print(f"   weight at mu top {f_mhi:.3f}, mu bottom {f_mlo:.3f}; E top {f_ehi:.3f}, E bottom {f_elo:.3f}")
    print(f"   implied mu0 = {mu0_mean:.3f} +- {mu0_sd:.3f} (R {R:.3f});  BV21 mu0 {m0:.3f} +- {s0:.3f}"
          f" -> diff {mu0_mean - m0:+.3f}")
    for t in band_txt:
        print("     " + t)
    rows_out.append(dict(label=label, cluster=cl, age=summ.loc["age", "mean"], age_sd=summ.loc["age", "std"],
                         mu=summ.loc["dm", "mean"], mu_sd=summ.loc["dm", "std"], E=summ.loc["ebv", "mean"],
                         E_sd=summ.loc["ebv", "std"], w_mu_top=f_mhi, w_mu_bot=f_mlo, w_E_top=f_ehi, w_E_bot=f_elo,
                         mu0=mu0_mean, mu0_sd=mu0_sd, mu0_bv21=m0, dmu0=mu0_mean - m0))
    # best cells in the posterior's box from the refined combined table
    c = pd.read_csv(f"{S}/{d}/combined_2d_ks_results.csv",
                    usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    c = c[(c.distance_modulus >= m_lo - 1e-6) & (c.distance_modulus <= m_hi + 1e-6) & (c.extinction_ebv >= e_lo - 1e-6)
          & (c.extinction_ebv <= e_hi + 1e-6)]
    best = c.nsmallest(5, "ks_statistic")
    for _, r in best.iterrows():
        print(f"     best: KS {r.ks_statistic:.4f} run {int(r.simulation_id)} age {r.age_gyr:.1f} mu {r.distance_modulus:.3f}"
              f" E {r.extinction_ebv:.3f} mu0 {r.distance_modulus - R * r.extinction_ebv:.3f}")
    # best cell per (run, age) inside box (what the posterior picks), top 1 %: edge shares
    bc = c.loc[c.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()]
    top = bc.nsmallest(max(10, len(bc) // 100), "ks_statistic")
    print(f"     top 1% of (run, age) best cells ({len(top)}): mu at top {np.mean(top.distance_modulus >= m_hi - tol_m):.2f}, "
          f"mu at bottom {np.mean(top.distance_modulus <= m_lo + tol_m):.2f}, E at top {np.mean(top.extinction_ebv >= e_hi - tol_e):.2f}, "
          f"E at bottom {np.mean(top.extinction_ebv <= e_lo + tol_e):.2f}; mean age {top.age_gyr.mean():.2f}")
pd.DataFrame(rows_out).to_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A3_distance_reddening_data/fit_box_audit.csv",
                              index=False, float_format="%.4f")
