#!/usr/bin/env python3
"""A5 statistics audit, step 2: cross-fit table of the 2D-KS statistics, from the per-(run, age) best cells written by
A5_reduce.py / a5_reduce_6791.py (red/<key>.csv: inside the fit's prior box and below its age limits).

For every fit: N fit stars; bootstrap null mean / sd (ddof 0, as posterior.py); best KS and its z; fraction of
(run, age) cells and of runs with KS <= null mean + k sd (k = 1, 2, 3); the strict posterior age at k = 1, 2, 3
(posterior.py weigh: cut, gaussian_kde(null, scott) density at the KS, one cell per (run, age)); the per-age best-KS
profile in null-sd units (valley widths z < 1, z < 2, penalties at best + 3 Gyr and best - 2 Gyr); weight on the mu and
E edges of the box; weighted correlations of age with mu, E, CMIXLA, [Fe/H]; differences from Ying (Table 7, 2D KS)
and from DSEP4 / DSEP3.  Also checks that the reported strict posteriors are reproduced (with the reported scripts'
age-limit handling), and computes sensitivity variants (uniform weights; monotone weights).

    a5_stats.py            -> ../stats_table.csv, profiles.csv, weights_k3/<key>.csv, a5_stats.log (stdout)
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

W = os.path.dirname(os.path.abspath(__file__))
AUD = os.path.dirname(W)
RED = f"{W}/red"
S = "/dartfs-hpc/scratch/f007058"
T = f"{S}/scmd_tb"
Y8 = f"{T}/ying8_W14v7/fits"
HOMEBOOT = "/dartfs-hpc/rc/home/8/f007058/Bootstrap/bootstrap_2d_ks_results.csv"

# Ying et al. 2025 Table 7 (main.tex tab:results), 2D KS rows: age, sd
YING = {"M15": (13.39, 0.39), "47Tuc": (11.76, 0.76), "NGC4147": (12.48, 0.54), "NGC5053": (13.14, 0.54),
        "NGC5466": (11.82, 0.73), "NGC6362": (11.61, 0.98), "M55": (12.22, 0.56), "M30": (12.57, 0.54)}
# key: (cluster, label, fit dir (bootstrap), reported posterior dir or None, reported script applied age limits?,
#       comparison fit (DSEP4 / DSEP3) or None, group)
FITS = {
    "M15_D4":         ("M15", "M15 DSEP4 (Ying box E>=0.08)", f"{T}/m15_final_mc_refined", "posterior_strict_yingbox", False, None, "other"),
    "M15_D4_grid":    ("M15", "M15 DSEP4 (whole grid)", f"{T}/m15_final_mc_refined", "posterior_strict", False, None, "other"),
    "M15_W":          ("M15", "M15 W (Ying box E>=0.08)", f"{T}/m15_final_W14v7_1000_refined", "posterior_strict_yingbox", False, "M15_D4", "disagree"),
    "M15_W_grid":     ("M15", "M15 W (whole grid)", f"{T}/m15_final_W14v7_1000_refined", "posterior_strict", False, "M15_D4_grid", "disagree"),
    "M15_yi":         ("M15", "M15 Ying iso (E 0-0.12)", f"{T}/m15_final_yingiso_refined", "posterior_strict", False, "M15_D4_grid", "other"),
    "M15_yi_yingbox": ("M15", "M15 Ying iso (E>=0.08)", f"{T}/m15_final_yingiso_refined", None, False, "M15_D4", "other"),
    "Tuc_D4":         ("47Tuc", "47 Tuc DSEP4 (D17)", f"{T}/tuc_final_mc_refined", "posterior_strict_D17", False, None, "agree"),
    "Tuc_W":          ("47Tuc", "47 Tuc W (D17)", f"{T}/tuc_final_W14v7_refined", "posterior_strict_D17", False, "Tuc_D4", "agree"),
    "NGC4147_W":      ("NGC4147", "NGC 4147 W", f"{Y8}/NGC4147_refined", "posterior_strict", True, None, "disagree"),
    "NGC4147_yi":     ("NGC4147", "NGC 4147 Ying iso", f"{Y8}/NGC4147_yingiso_refined", "posterior_strict", True, None, "other"),
    "NGC5053_W":      ("NGC5053", "NGC 5053 W", f"{Y8}/NGC5053_refined", "posterior_strict", True, None, "other"),
    "NGC5466_W":      ("NGC5466", "NGC 5466 W", f"{Y8}/NGC5466_refined", "posterior_strict", True, None, "agree"),
    "NGC6362_W":      ("NGC6362", "NGC 6362 W", f"{Y8}/NGC6362_refined", "posterior_strict", True, None, "disagree"),
    "M55_W":          ("M55", "M55 W", f"{Y8}/M55_refined", "posterior_strict", True, None, "disagree"),
    "M30_W":          ("M30", "M30 W", f"{Y8}/M30_refined", "posterior_strict", True, None, "disagree"),
    "NGC6791_New":    ("NGC6791", "NGC 6791 DSEP3 New (KTTAU 0/5)", None, None, True, None, "reference"),
    "NGC6791_W14feh": ("NGC6791", "NGC 6791 W14feh (KTTAU 0/5)", None, None, True, "NGC6791_New", "agree"),
}
REPORTED_6791 = {"NGC6791_New": (8.534, 0.647), "NGC6791_W14feh": (8.390, 0.668)}   # scmd_6way_comparison.txt


def boot_ks(key):
    d = FITS[key][2]
    return pd.read_csv(HOMEBOOT if d is None else f"{d}/bootstrap_2d_ks_results.csv", usecols=["ks_statistic"]).ks_statistic.values


def wmean_sd(x, w):
    w = np.asarray(w, float) / np.sum(w)
    m = np.sum(w * x)
    return m, np.sqrt(np.sum(w * (x - m) ** 2))


def wcorr(x, y, w):
    w = np.asarray(w, float) / np.sum(w)
    mx, my = np.sum(w * x), np.sum(w * y)
    c = np.sum(w * (x - mx) * (y - my))
    return c / np.sqrt(np.sum(w * (x - mx) ** 2) * np.sum(w * (y - my) ** 2))


def weigh(red, boot, k, kde):
    """posterior.py weigh on per-(run, age) best cells: KS <= mean + k sd, weight = null KDE density at the KS."""
    m0, s0 = boot.mean(), boot.std()
    g = red[red.ks <= m0 + k * s0].copy()
    if g.empty:
        return g.assign(w=[])
    dens = kde(g.ks.values)
    g["w"] = dens / dens.sum()
    return g


def box_edges(meta, red):
    """mu and E limits actually available: the prior box intersected with the grid (refined grid for E)."""
    if "grid_dm" not in meta:                      # NGC 6791: whole grid
        return tuple(meta["box"])
    dm = np.arange(*meta["grid_dm"])
    eb = np.arange(*meta["grid_ebv"])
    b = meta["box"]
    return (max(b[0], dm[0]), min(b[1], dm[-1]), max(b[2], eb[0]), min(b[3], eb[-1]))


def contiguous(ages, z, ibest, k):
    i0 = i1 = ibest
    while i0 - 1 >= 0 and z[i0 - 1] < k:
        i0 -= 1
    while i1 + 1 < len(z) and z[i1 + 1] < k:
        i1 += 1
    return ages[i0], ages[i1]


def main():
    rows, profs = [], []
    os.makedirs(f"{W}/weights_k3", exist_ok=True)
    for key, (cl, label, d, rep_dir, rep_agelim, cmp, group) in FITS.items():
        meta = json.load(open(f"{RED}/{key}_meta.json"))
        red = pd.read_csv(f"{RED}/{key}.csv")
        mc = pd.read_csv(f"{RED}/{key}_mc.csv").rename(columns={"simulation_id": "run"})
        boot = boot_ks(key)
        kde = gaussian_kde(boot, bw_method="scott")
        m0, s0 = float(boot.mean()), float(boot.std())
        n_obs = int(meta["n_observed"][0])
        step = float(np.round(np.median(np.diff(np.sort(red.age.unique()))), 3))
        r = {"key": key, "cluster": cl, "fit": label, "group": group, "N_fit_stars": n_obs,
             "runs": int(red.run.nunique()), "run_age_cells": len(red), "age_step": step,
             "age_grid_min": float(red.age.min()), "age_grid_max": float(red.age.max()),
             "null_mean": m0, "null_sd": s0, "null_sd_x_sqrtN": s0 * np.sqrt(n_obs), "null_mean_x_sqrtN": m0 * np.sqrt(n_obs)}
        # --- reproduction of the reported strict posterior (reported scripts' age-limit handling)
        if rep_dir is not None:
            rep = pd.read_csv(f"{d}/{rep_dir}/posterior_summary.csv").set_index("parameter").loc["age"]
            rr = red if rep_agelim else pd.read_csv(f"{RED}/{key}_noagelim.csv")
            g = weigh(rr, boot, 3, kde)
            am, asd = wmean_sd(g.age.values, g.w.values)
            r.update(reported_age=float(rep["mean"]), reported_sd=float(rep["std"]), reported_cells=int(rep["rows"]),
                     reported_runs=int(rep["runs"]), repro_age=am, repro_sd=asd, repro_cells=len(g), repro_runs=int(g.run.nunique()))
        elif key in REPORTED_6791:
            r.update(reported_age=REPORTED_6791[key][0], reported_sd=REPORTED_6791[key][1])
        # --- best fit
        b = red.loc[red.ks.idxmin()]
        r.update(best_ks=float(b.ks), best_z=(float(b.ks) - m0) / s0, best_run=int(b.run), best_age=float(b.age),
                 best_mu=float(b.mu), best_E=float(b.E))
        run_best = red.groupby("run").ks.min()
        r["median_run_best_z"] = float((run_best.median() - m0) / s0)
        # --- pass fractions and strict ages at k = 1, 2, 3
        for k in (1, 2, 3):
            cut = m0 + k * s0
            r[f"cut_k{k}"] = cut
            r[f"frac_cells_k{k}"] = float((red.ks <= cut).mean())
            r[f"frac_runs_k{k}"] = float((run_best <= cut).mean())
            r[f"n_runs_k{k}"] = int((run_best <= cut).sum())
            g = weigh(red, boot, k, kde)
            if len(g):
                am, asd = wmean_sd(g.age.values, g.w.values)
                r[f"age_k{k}"], r[f"age_sd_k{k}"] = am, asd
                r[f"n_cells_k{k}"] = len(g)
            else:
                r[f"age_k{k}"] = r[f"age_sd_k{k}"] = np.nan
                r[f"n_cells_k{k}"] = 0
        # --- per-age best-KS profile in null-sd units
        prof = red.groupby("age").ks.min().sort_index()
        ages, z = prof.index.values, ((prof.values - m0) / s0)
        ib = int(np.argmin(z))
        a_best = float(ages[ib])
        r["profile_best_age"] = a_best
        for k in (1, 2, 3):
            r[f"valley_total_z{k}_Gyr"] = float((z < k).sum() * step)
            lo, hi = contiguous(ages, z, ib, k)
            r[f"valley_lo_z{k}"], r[f"valley_hi_z{k}"] = float(lo), float(hi)
        for dage, name in ((3.0, "z_best_plus3"), (-2.0, "z_best_minus2"), (1.0, "z_best_plus1"), (-1.0, "z_best_minus1")):
            a = a_best + dage
            r[name] = float(np.interp(a, ages, z)) if ages[0] - 1e-9 <= a <= ages[-1] + 1e-9 else np.nan
        r["z_at_grid_top"] = float(z[-1])
        r["z_at_grid_bottom"] = float(z[0])
        r["best_at_grid_age_edge"] = bool(ib == 0 or ib == len(z) - 1)
        for a, zz in zip(ages, z):
            profs.append({"key": key, "age": float(a), "z": float(zz), "ks": float(prof.loc[a]),
                          "n_runs_z3": int(((red.age == a) & (red.ks <= m0 + 3 * s0)).sum())})
        # --- strict (k = 3) posterior: edges, z bands, correlations, effective runs
        g = weigh(red, boot, 3, kde).merge(mc, on="run", how="left")
        g.to_csv(f"{W}/weights_k3/{key}.csv", index=False)
        mu_lo, mu_hi, e_lo, e_hi = box_edges(meta, red)
        r.update(box_mu_lo=mu_lo, box_mu_hi=mu_hi, box_E_lo=e_lo, box_E_hi=e_hi)
        on = lambda x, v, tol: np.abs(x - v) < tol
        r["w_mu_lo_edge"] = float(g.w[on(g.mu, mu_lo, 5e-4)].sum())
        r["w_mu_hi_edge"] = float(g.w[on(g.mu, mu_hi, 5e-4)].sum())
        r["w_E_lo_edge"] = float(g.w[on(g.E, e_lo, 5e-5)].sum())
        r["w_E_hi_edge"] = float(g.w[on(g.E, e_hi, 5e-5)].sum())
        r["w_any_edge"] = float(g.w[on(g.mu, mu_lo, 5e-4) | on(g.mu, mu_hi, 5e-4) | on(g.E, e_lo, 5e-5) | on(g.E, e_hi, 5e-5)].sum())
        r["cells_k3_on_any_edge"] = float((on(g.mu, mu_lo, 5e-4) | on(g.mu, mu_hi, 5e-4) | on(g.E, e_lo, 5e-5) | on(g.E, e_hi, 5e-5)).mean())
        zc = (g.ks - m0) / s0
        for lo, hi in ((-9, 0), (0, 1), (1, 2), (2, 3.01)):
            r[f"w_z_{lo if lo > -9 else 'lt'}_{hi if hi < 3 else 3}"] = float(g.w[(zc > lo) & (zc <= hi)].sum())
        wr = g.groupby("run").w.sum()
        r["n_eff_runs"] = float(1.0 / np.sum(wr.values ** 2))
        r["top5_runs_weight"] = float(wr.sort_values(ascending=False).head(5).sum())
        for col, name in (("mu", "mu"), ("E", "E"), ("CMIXLA", "cmix"), ("FeH", "feh")):
            ok = g[col].notna() if col in g else None
            r[f"corr_age_{name}"] = float(wcorr(g.age[ok].values, g[col][ok].values, g.w[ok].values)) if ok is not None and ok.sum() > 2 else np.nan
        for col, name in (("mu", "mu"), ("E", "E"), ("CMIXLA", "cmix"), ("FeH", "feh")):
            if col in g:
                ok = g[col].notna()
                r[f"post_{name}"], r[f"post_{name}_sd"] = wmean_sd(g[col][ok].values, g.w[ok].values)
        # --- sensitivity: uniform weights within 3 sd; monotone weights (Gaussian above the best, s = sd/sqrt2;
        # p-value of the null)
        g3 = red[red.ks <= m0 + 3 * s0]
        r["age_uniform_k3"], r["age_uniform_k3_sd"] = wmean_sd(g3.age.values, np.ones(len(g3)))
        best = red.ks.min()
        for s, name in ((s0 / np.sqrt(2), "gauss_sd_over_sqrt2"), (s0, "gauss_sd")):
            w = np.exp(-0.5 * ((red.ks.values - best) / s) ** 2)
            r[f"age_{name}"], r[f"age_{name}_sd"] = wmean_sd(red.age.values, w)
            r[f"neff_runs_{name}"] = float(1 / np.sum((pd.Series(w / w.sum()).groupby(red.run.values).sum().values) ** 2))
        srt = np.sort(boot)
        pval = 1.0 - np.searchsorted(srt, red.ks.values, side="left") / len(srt)
        r["age_pvalue"], r["age_pvalue_sd"] = wmean_sd(red.age.values, pval) if pval.sum() > 0 else (np.nan, np.nan)
        # --- comparisons
        if cl in YING:
            r["ying_age"], r["ying_sd"] = YING[cl]
            r["diff_k3_minus_ying"] = r["age_k3"] - YING[cl][0]
            r["diff_k1_minus_ying"] = r["age_k1"] - YING[cl][0]
            r["diff_best_minus_ying"] = a_best - YING[cl][0]
        rows.append(r)
    tab = pd.DataFrame(rows).set_index("key")
    for key, (_, _, _, _, _, cmp, _) in FITS.items():
        if cmp is not None:
            tab.loc[key, "cmp_fit"] = cmp
            tab.loc[key, "diff_k3_minus_cmp"] = tab.loc[key, "age_k3"] - tab.loc[cmp, "age_k3"]
            tab.loc[key, "diff_bestage_minus_cmp"] = tab.loc[key, "profile_best_age"] - tab.loc[cmp, "profile_best_age"]
    tab.to_csv(f"{AUD}/stats_table.csv", float_format="%.6g")
    pd.DataFrame(profs).to_csv(f"{W}/profiles.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 40)
    show = ["N_fit_stars", "runs", "null_mean", "null_sd", "best_ks", "best_z", "frac_cells_k1", "frac_cells_k3",
            "frac_runs_k1", "frac_runs_k3", "age_k1", "age_k2", "age_k3", "age_sd_k3", "profile_best_age"]
    print(tab[show].round(4).to_string())
    print()
    print(tab[[c for c in ("reported_age", "repro_age", "reported_sd", "repro_sd", "reported_cells", "repro_cells",
                           "reported_runs", "repro_runs") if c in tab]].round(4).to_string())
    print()
    print(tab[["valley_total_z1_Gyr", "valley_total_z2_Gyr", "valley_lo_z1", "valley_hi_z1", "valley_lo_z2", "valley_hi_z2",
               "z_best_minus2", "z_best_plus3", "z_at_grid_top", "best_at_grid_age_edge"]].round(3).to_string())
    print()
    print(tab[["w_mu_lo_edge", "w_mu_hi_edge", "w_E_lo_edge", "w_E_hi_edge", "w_any_edge", "corr_age_mu", "corr_age_E",
               "corr_age_cmix", "corr_age_feh", "n_eff_runs", "top5_runs_weight"]].round(3).to_string())
    print()
    print(tab[[c for c in tab if c.startswith("w_z_")] + ["age_uniform_k3", "age_gauss_sd_over_sqrt2", "age_gauss_sd_over_sqrt2_sd",
                                                     "age_pvalue", "age_pvalue_sd", "ying_age", "diff_k3_minus_ying",
                                                     "diff_best_minus_ying", "diff_k3_minus_cmp"]].round(3).to_string())


if __name__ == "__main__":
    main()
