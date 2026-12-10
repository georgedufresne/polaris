#!/usr/bin/env python3
"""A5 statistics audit, step 3: extra diagnostics from the reduced tables (red/) and the k = 3 weights (weights_k3/).

1. Strict posterior vs the top of the age grid: the posterior recomputed with the age grid cut at lower tops.
2. Where the strict weight sits in age: share in the top 1 / 2 Gyr of the grid, above Ying + 2 Gyr, per-age passing runs.
3. Old-side and young-side KS slope of the per-age profile (KS per Gyr, and null sd per Gyr).
4. Runs present in the combined table but dropped from runs.txt (failed refinement): their share of the weight.
5. Age limits: how many runs are cut below the grid top, and the weight lost.
6. Separation test: each diagnostic for the agree group (47 Tuc DSEP4/W, NGC 5466 W, NGC 6791 W14feh) and the
   disagree group (NGC 4147 W, M55 W, M15 W, NGC 6362 W).
    a5_extra.py  -> extra.log (stdout), separation.csv
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

W = os.path.dirname(os.path.abspath(__file__))
AUD = os.path.dirname(W)
RED = f"{W}/red"
tab = pd.read_csv(f"{AUD}/stats_table.csv").set_index("key")
prof = pd.read_csv(f"{W}/profiles.csv")
import importlib.util
spec = importlib.util.spec_from_file_location("a5s", f"{W}/a5_stats.py")
a5s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a5s)
FITS = a5s.FITS

print("== 1. strict (k = 3) posterior age vs the top of the age grid (cells above the new top removed)")
rec = []
for key in FITS:
    red = pd.read_csv(f"{RED}/{key}.csv")
    boot = a5s.boot_ks(key)
    kde = gaussian_kde(boot, bw_method="scott")
    top = red.age.max()
    out = {"key": key, "grid_top": top}
    for cut_top in (top, top - 1, top - 2, top - 3):
        g = a5s.weigh(red[red.age <= cut_top + 1e-9], boot, 3, kde)
        out[f"age_top{cut_top:.0f}"] = a5s.wmean_sd(g.age.values, g.w.values)[0] if len(g) else np.nan
    rec.append(out)
    print(f"  {key:15s} top {top:4.1f}: " + "  ".join(f"{k[7:]}: {v:6.2f}" for k, v in out.items() if k.startswith("age_top")))

print("\n== 2. where the strict weight sits")
for key in FITS:
    g = pd.read_csv(f"{W}/weights_k3/{key}.csv")
    top = tab.loc[key, "age_grid_max"]
    s = f"  {key:15s} top 1 Gyr {g.w[g.age > top - 1 + 1e-9].sum():.3f}  top 2 Gyr {g.w[g.age > top - 2 + 1e-9].sum():.3f}"
    if not np.isnan(tab.loc[key].get("ying_age", np.nan)):
        y = tab.loc[key, "ying_age"]
        s += f"  > Ying+2 {g.w[g.age > y + 2].sum():.3f}  < Ying-2 {g.w[g.age < y - 2].sum():.3f}  within Ying+-1 {g.w[(g.age - y).abs() <= 1].sum():.3f}"
    print(s)
print("\n   runs passing 3 sigma per age (every 1 Gyr):")
for key in FITS:
    p = prof[prof.key == key].set_index("age")
    sel = [a for a in p.index if abs(a - round(a)) < 1e-6]
    print(f"  {key:15s} " + " ".join(f"{a:.0f}:{int(p.loc[a, 'n_runs_z3'])}" for a in sel))

print("\n== 3. profile slopes (best KS per age): KS per Gyr and null sd per Gyr, fitted over 2 Gyr on each side of the best age")
slopes = []
for key in FITS:
    p = prof[prof.key == key].sort_values("age")
    a0 = tab.loc[key, "profile_best_age"]
    sd = tab.loc[key, "null_sd"]
    o = p[(p.age >= a0) & (p.age <= a0 + 2.0 + 1e-9)]
    y = p[(p.age <= a0) & (p.age >= a0 - 2.0 - 1e-9)]
    so = np.polyfit(o.age, o.ks, 1)[0] if len(o) >= 3 else np.nan
    sy = -np.polyfit(y.age, y.ks, 1)[0] if len(y) >= 3 else np.nan
    slopes.append({"key": key, "old_slope_ks_per_gyr": so, "young_slope_ks_per_gyr": sy,
                   "old_slope_sd_per_gyr": so / sd, "young_slope_sd_per_gyr": sy / sd})
    print(f"  {key:15s} old side {so:+.5f} KS/Gyr = {so / sd:+.2f} sd/Gyr ({len(o)} ages)   young side {sy:+.5f} = {sy / sd:+.2f} sd/Gyr ({len(y)} ages)")
slopes = pd.DataFrame(slopes).set_index("key")

print("\n== 4. runs in the combined table but not in runs.txt (refinement failed; only stage-2 grid rows)")
for key, f in FITS.items():
    d = f[2]
    if d is None:
        continue
    runs_txt = set(int(x) for x in open(f"{d}/runs.txt").read().split())
    g = pd.read_csv(f"{W}/weights_k3/{key}.csv")
    red = pd.read_csv(f"{RED}/{key}.csv")
    extra = set(red.run) - runs_txt
    if extra:
        print(f"  {key:15s} {len(extra)} runs {sorted(extra)}: share of strict weight {g.w[g.run.isin(extra)].sum():.4f}; "
              f"source of their rows: {red[red.run.isin(extra)].source.value_counts().to_dict()}")

print("\n== 5. age limits: runs limited below the grid top, and their share of the strict weight at ages < limit")
LIM = {"M15_D4": "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_mc/m15_age_limits_d4mc.json",
       "M15_W_grid": "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/m15_age_limits.json",
       "M15_yi": "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json",
       "Tuc_D4": "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_mc/tuc_age_limits_d4mc.json",
       "Tuc_W": "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_W14v7/tuc_age_limits_W14v7.json"}
Y8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
for cl in ("NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30"):
    LIM[f"{cl}_W"] = f"{Y8}/fits/{cl}/age_limits.json"
LIM["NGC4147_yi"] = f"{Y8}/iso_ying/NGC4147/age_limits_ying.json"
for key, p in LIM.items():
    lim = pd.Series({int(k): float(v) for k, v in json.load(open(p)).items()})
    red = pd.read_csv(f"{RED}/{key}.csv")
    top = red.age.max()
    lim = lim[lim.index.isin(set(red.run))]
    n_lim = int((lim <= top + 1e-6).sum())
    print(f"  {key:15s} runs {len(lim)}; limited at or below the grid top ({top}): {n_lim}; "
          f"limit quantiles 5/25/50%: {lim.quantile(0.05):.1f} {lim.quantile(0.25):.1f} {lim.quantile(0.5):.1f}")
for key in ("Tuc_D4", "M15_D4_grid"):
    a = pd.read_csv(f"{RED}/{key}.csv")
    b = pd.read_csv(f"{RED}/{key}_noagelim.csv")
    m = b.merge(a, on=["run", "age"], how="left", indicator=True)
    extra = m[m["_merge"] == "left_only"]
    boot = a5s.boot_ks(key)
    cut = boot.mean() + 3 * boot.std()
    print(f"  {key}: (run, age) cells at/above the age limit kept by the reported script: {len(extra)}; "
          f"of them with KS <= 3 sigma: {(extra.ks_x <= cut).sum()}")

print("\n== 6. separation of agree / disagree groups")
A = ["Tuc_D4", "Tuc_W", "NGC5466_W", "NGC6791_W14feh"]
B = ["NGC4147_W", "M55_W", "M15_W_grid", "NGC6362_W"]
B2 = ["NGC4147_W", "M55_W", "M15_W", "NGC6362_W"]
t = tab.join(slopes)
t["post_minus_bestage"] = t.age_k3 - t.profile_best_age
t["width_ratio_sd_k3"] = t.age_sd_k3
cols = ["N_fit_stars", "null_sd", "best_z", "median_run_best_z", "frac_cells_k3", "frac_runs_k3", "valley_total_z1_Gyr",
        "valley_total_z2_Gyr", "z_best_minus2", "z_best_plus3", "z_at_grid_top", "old_slope_sd_per_gyr",
        "young_slope_sd_per_gyr", "w_any_edge", "w_mu_lo_edge", "w_mu_hi_edge", "w_E_lo_edge", "w_E_hi_edge",
        "corr_age_mu", "corr_age_E", "corr_age_cmix", "corr_age_feh", "n_eff_runs", "w_z_lt_0", "w_z_2_3",
        "post_minus_bestage", "age_sd_k3"]
sep = []
for c in cols:
    a, b, b2 = t.loc[A, c].astype(float), t.loc[B, c].astype(float), t.loc[B2, c].astype(float)
    clean = (a.min() > b.max()) or (a.max() < b.min())
    clean2 = (a.min() > b2.max()) or (a.max() < b2.min())
    sep.append({"diagnostic": c, "agree_" + "/".join(A): " ".join(f"{v:.3g}" for v in a),
                "disagree_" + "/".join(B): " ".join(f"{v:.3g}" for v in b), "M15_W_box": f"{t.loc['M15_W', c]:.3g}",
                "clean_separation(grid M15 W)": clean, "clean_separation(box M15 W)": clean2,
                "others NGC4147_yi/NGC5053_W/M15_yi/M15_D4": " ".join(f"{t.loc[k, c]:.3g}" for k in ("NGC4147_yi", "NGC5053_W", "M15_yi", "M15_D4"))})
sep = pd.DataFrame(sep)
sep.to_csv(f"{W}/separation.csv", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 60)
print(sep.to_string(index=False))
