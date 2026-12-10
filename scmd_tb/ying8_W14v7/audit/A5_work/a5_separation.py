#!/usr/bin/env python3
"""A5 statistics audit, step 4: which 2D-KS diagnostics separate the fits that agree with the reference age (Ying 2025
Table 7 2D KS; NGC 6791 W14feh vs DSEP3 New) from those that do not?  Reads ../stats_table.csv, red/, profiles.csv.
Tension t = (age_k3 - ref) / sqrt(sd_k3^2 + sd_ref^2).  For every diagnostic: values per fit, group means, whether a
threshold separates the groups cleanly, and Spearman rank correlation with |t| over all fits with a reference.
Extra diagnostics computed here: d_age_top1 = strict age(full grid) - strict age(grid top lowered by 1 Gyr) (how much
the age ceiling sets the answer); old_contrast = min z over ages >= best+2 Gyr (or the oldest ages) minus best z;
w_top1 = strict weight in the top 1 Gyr of the grid.
    a5_separation.py -> separation_v2.csv, separation_v2.log (stdout)
"""
import importlib.util
import os

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr

W = os.path.dirname(os.path.abspath(__file__))
AUD = os.path.dirname(W)
spec = importlib.util.spec_from_file_location("a5s", f"{W}/a5_stats.py")
a5s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a5s)
tab = pd.read_csv(f"{AUD}/stats_table.csv").set_index("key")
prof = pd.read_csv(f"{W}/profiles.csv")
REF = {k: (tab.loc[k, "ying_age"], tab.loc[k, "ying_sd"]) for k in tab.index if pd.notna(tab.loc[k, "ying_age"])}
REF["NGC6791_W14feh"] = (tab.loc["NGC6791_New", "age_k3"], tab.loc["NGC6791_New", "age_sd_k3"])
AGREE = ["Tuc_D4", "Tuc_W", "NGC5466_W", "NGC6791_W14feh", "NGC4147_yi"]
DISAGREE = ["NGC4147_W", "M55_W", "M30_W", "M15_W", "M15_W_grid", "NGC6362_W"]
OTHER = ["NGC5053_W", "M15_D4", "M15_D4_grid", "M15_yi", "M15_yi_yingbox"]
rows = []
for key in AGREE + DISAGREE + OTHER:
    r = tab.loc[key]
    ref, rsd = REF[key]
    red = pd.read_csv(f"{W}/red/{key}.csv")
    boot = a5s.boot_ks(key)
    kde = gaussian_kde(boot, bw_method="scott")
    top = red.age.max()
    g1 = a5s.weigh(red[red.age <= top - 1 + 1e-9], boot, 3, kde)
    a1 = a5s.wmean_sd(g1.age.values, g1.w.values)[0] if len(g1) else np.nan
    g = pd.read_csv(f"{W}/weights_k3/{key}.csv")
    p = prof[prof.key == key].sort_values("age")
    zb, ab = p.z.min(), p.age.values[np.argmin(p.z.values)]
    old = p[p.age >= ab + 2 - 1e-9]
    rows.append({"key": key, "group": "agree" if key in AGREE else "disagree" if key in DISAGREE else "other",
                 "age_k3": r.age_k3, "sd_k3": r.age_sd_k3, "ref": ref, "ref_sd": rsd,
                 "t": (r.age_k3 - ref) / np.hypot(r.age_sd_k3, rsd), "bestage_minus_ref": r.profile_best_age - ref,
                 "N": r.N_fit_stars, "null_sd": r.null_sd, "best_z": r.best_z, "median_run_best_z": r.median_run_best_z,
                 "frac_runs_k3": r.frac_runs_k3, "frac_cells_k3": r.frac_cells_k3, "n_eff_runs": r.n_eff_runs,
                 "valley_z1_Gyr": r.valley_total_z1_Gyr, "valley_z2_Gyr": r.valley_total_z2_Gyr,
                 "z_best_minus2": r.z_best_minus2, "z_best_plus3": r.z_best_plus3, "z_at_grid_top": r.z_at_grid_top,
                 "old_contrast": (old.z.min() - zb) if len(old) else np.nan,
                 "top_minus_best_age": top - ab, "best_at_age_edge": float(r.best_at_grid_age_edge),
                 "w_top1": float(g.w[g.age > top - 1 + 1e-9].sum()), "d_age_top1": r.age_k3 - a1,
                 "w_any_edge": r.w_any_edge, "w_mu_edges": r.w_mu_lo_edge + r.w_mu_hi_edge,
                 "w_E_edges": r.w_E_lo_edge + r.w_E_hi_edge, "corr_age_mu": r.corr_age_mu, "corr_age_E": r.corr_age_E,
                 "corr_age_cmix": r.corr_age_cmix, "corr_age_feh": r.corr_age_feh,
                 "k1_minus_k3": r.age_k1 - r.age_k3 if pd.notna(r.age_k1) else np.nan,
                 "gauss_minus_k3": r.age_gauss_sd_over_sqrt2 - r.age_k3, "uniform_minus_k3": r.age_uniform_k3 - r.age_k3})
d = pd.DataFrame(rows).set_index("key")
d.to_csv(f"{W}/separation_v2.csv", float_format="%.5g")
pd.set_option("display.width", 300)
pd.set_option("display.max_columns", 50)
print(d[["group", "age_k3", "sd_k3", "ref", "t", "bestage_minus_ref"]].round(3).to_string())
print()
out = []
for c in d.columns[6:]:
    a, b = d.loc[AGREE, c].astype(float), d.loc[DISAGREE, c].astype(float)
    ok = d[c].notna()
    rho = spearmanr(d.t.abs()[ok], d[c][ok].astype(float)).correlation if ok.sum() > 4 else np.nan
    clean = (a.dropna().min() > b.dropna().max()) or (a.dropna().max() < b.dropna().min())
    # separation without the NGC 4147 yingiso fit (it agrees despite small N; tests whether N alone separates)
    a2 = d.loc[[k for k in AGREE if k != "NGC4147_yi"], c].astype(float)
    clean2 = (a2.dropna().min() > b.dropna().max()) or (a2.dropna().max() < b.dropna().min())
    out.append({"diagnostic": c, "agree_mean": a.mean(), "disagree_mean": b.mean(), "agree": " ".join(f"{v:.3g}" for v in a),
                "disagree": " ".join(f"{v:.3g}" for v in b), "clean": clean, "clean_wo_4147yi": clean2,
                "spearman_abs_t_all17": rho, "n": int(ok.sum())})
o = pd.DataFrame(out)
print(o.round(3).to_string(index=False))
o.to_csv(f"{W}/separation_v2_summary.csv", index=False, float_format="%.4g")
