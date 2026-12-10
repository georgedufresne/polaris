#!/usr/bin/env python3
"""F01 verification: from primary fit files recompute strict posterior age (weighted mean/sd of posterior_weights.csv,
P_KS_normalized), age after dropping the top 1 Gyr / ages > 14 Gyr (renormalise; weights are global), grid top,
global best cell, per-age min-KS profile in null-sigma units, n_obs, null mean/sd."""
import json, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
F = f"{B}/ying8_W14v7/fits"
FITS = {  # key: (dir, posterior subdir, Ying ref age, sd)
 "M55_W": (f"{F}/M55_refined", "posterior_strict", 12.22, 0.56),
 "M30_W": (f"{F}/M30_refined", "posterior_strict", 12.57, 0.54),
 "M15_W_yingbox": (f"{B}/m15_final_W14v7_1000_refined", "posterior_strict_yingbox", 13.39, 0.39),
 "M15_W_grid": (f"{B}/m15_final_W14v7_1000_refined", "posterior_strict", 13.39, 0.39),
 "NGC4147_W": (f"{F}/NGC4147_refined", "posterior_strict", 12.48, 0.54),
 "NGC4147_yi": (f"{F}/NGC4147_yingiso_refined", "posterior_strict", 12.48, 0.54),
 "NGC6362_W": (f"{F}/NGC6362_refined", "posterior_strict", 11.61, 0.98),
 "NGC5466_W": (f"{F}/NGC5466_refined", "posterior_strict", 11.82, 0.73),
 "NGC5053_W": (f"{F}/NGC5053_refined", "posterior_strict", 13.14, 0.54),
 "Tuc_D4": (f"{B}/tuc_final_mc_refined", "posterior_strict_D17", 11.76, 0.76),
 "Tuc_W": (f"{B}/tuc_final_W14v7_refined", "posterior_strict_D17", 11.76, 0.76),
 "M15_D4_yingbox": (f"{B}/m15_final_mc_refined", "posterior_strict_yingbox", 13.39, 0.39),
 "M15_yi": (f"{B}/m15_final_yingiso_refined", "posterior_strict", 13.39, 0.39),
}
def wms(a, w):
    w = w / w.sum(); m = (a * w).sum(); return m, np.sqrt(((a - m) ** 2 * w).sum())
rows = []
for k, (d, p, ref, rsd) in FITS.items():
    pw = pd.read_csv(f"{d}/{p}/posterior_weights.csv", usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized", "n_observed", "simulation_id"])
    c = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic", "age_gyr", "distance_modulus", "extinction_ebv", "simulation_id"])
    bs = json.load(open(f"{d}/bootstrap_summary.json"))
    nm, ns = bs["ks_mean"], bs["ks_std"]
    a, w = pw.age_gyr.values, pw.P_KS_normalized.values
    m, s = wms(a, w)
    top = c.age_gyr.max()
    # posterior box (yingbox) may limit mu/E; use the posterior's own range for the box-restricted profile
    if "yingbox" in p or "D17" in p:
        lo, hi = pw.distance_modulus.min(), pw.distance_modulus.max()
        c = c[(c.distance_modulus >= lo - 1e-6) & (c.distance_modulus <= hi + 1e-6) & (c.extinction_ebv >= pw.extinction_ebv.min() - 1e-6) & (c.extinction_ebv <= pw.extinction_ebv.max() + 1e-6)]
    prof = c.groupby(c.age_gyr.round(2)).ks_statistic.min()
    z = (prof - nm) / ns
    ab = z.idxmin(); zb = z.min()
    def zat(x):
        x = round(x, 2); return float(z.loc[x]) if x in z.index else np.nan
    old = z[z.index >= ab + 2 - 1e-9]
    i = c.ks_statistic.idxmin(); bc = c.loc[i]
    sel1 = a <= top - 1 + 1e-9; sel14 = a <= 14 + 1e-9
    m1 = wms(a[sel1], w[sel1])[0] if sel1.any() else np.nan
    m14 = wms(a[sel14], w[sel14])[0] if sel14.any() else np.nan
    rows.append(dict(key=k, N=int(pw.n_observed.iloc[0]), null_mean=nm, null_sd=ns, strict=m, sd=s, ref=ref,
        t=(m - ref) / np.hypot(s, rsd), runs_w=pw.simulation_id.nunique(), grid_top=top, prof_best_age=ab,
        best_cell=f"{bc.age_gyr}/{bc.distance_modulus}/{bc.extinction_ebv}", best_z=zb, z_top=zat(top),
        z_best_p3=zat(ab + 3), old_contrast=(old.min() - zb) if len(old) else np.nan,
        w_top1=w[~sel1].sum() / w.sum(), age_top1cut=m1, d_age_top1=m - m1, age_le14=m14, w_gt14=w[~sel14].sum() / w.sum(),
        pw_mu=f"{pw.distance_modulus.min()}-{pw.distance_modulus.max()}", pw_E=f"{pw.extinction_ebv.min()}-{pw.extinction_ebv.max()}"))
d = pd.DataFrame(rows).set_index("key")
pd.set_option("display.width", 300); pd.set_option("display.max_columns", 40)
print(d.round(4).to_string())
d.to_csv(os.path.join(os.path.dirname(__file__), "f01_check.csv"), float_format="%.5g")
print()
for col in ["N", "null_sd", "best_z", "z_top", "old_contrast", "d_age_top1", "w_top1"]:
    ok = d[col].notna()
    print(col, "spearman vs |t| (all fits):", round(spearmanr(d.t.abs()[ok], d[col][ok]).correlation, 3), "n", ok.sum())
