"""M55 W fit (ying8_W14v7/fits/M55_refined): production strict posterior vs literature priors from L3_M55 (read-only on the fits).
Production rule reproduced with the frozen posterior.weigh (as in audit/A3_scripts/distance_prior_test_v2.py).
Gaussian variants weight = null-KDE density x prior, best (run, age) cell by the product."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P  # noqa: E402
D = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/M55_refined"
LIMF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/M55/age_limits.json"
MU606, S606, E68, S68, MU0, SMU0, R = 13.881, 0.070, 0.120, 0.013, 13.56, 0.06, 2.68
rows = pd.read_csv(f"{D}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
lim_age = {int(k): v for k, v in json.load(open(LIMF)).items()}
rows = rows[rows.age_gyr < rows.simulation_id.map(lim_age) - 1e-6]
rows = rows[(rows.distance_modulus.between(13.8 - 1e-6, 14.1 + 1e-6)) & (rows.extinction_ebv.between(0.08 - 1e-6, 0.15 + 1e-6))]
boot = pd.read_csv(f"{D}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
lim = boot.mean() + 3 * boot.std()
print(f"rows {len(rows)}; grid mu606 {rows.distance_modulus.min():.3f}-{rows.distance_modulus.max():.3f}, E68 {rows.extinction_ebv.min():.3f}-{rows.extinction_ebv.max():.3f}; null cut {lim:.4f}")
def desc(w, tag):
    if w is None or len(w) == 0: return print(f"  {tag:44s}: no cell passes")
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = w.age_gyr.values; m = np.sum(p * a)
    mu, e = w.distance_modulus.values, w.extinction_ebv.values
    print(f"  {tag:44s}: age {m:6.2f} +- {np.sqrt(np.sum(p*(a-m)**2)):4.2f} ({len(w)} rows, {w.simulation_id.nunique()} runs) mu {np.sum(p*mu):.3f} E {np.sum(p*e):.4f} mu0 {np.sum(p*(mu-R*e)):.3f}; share mu<=13.805 {p[mu<=13.805].sum():.2f}")
def gauss(df, f):
    df = df[df.ks_statistic <= lim].copy()
    df["prod"] = gaussian_kde(boot, bw_method="scott")(df.ks_statistic.values) * f(df)
    df = df.loc[df.groupby(["simulation_id", "age_gyr"])["prod"].idxmax()]
    df["P_KS_normalized"] = df["prod"] / df["prod"].sum(); return df
summ = pd.read_csv(f"{D}/posterior_strict/posterior_summary.csv").set_index("parameter")
print(f"  production posterior_summary: age {summ.loc['age','mean']:.2f} +- {summ.loc['age','std']:.2f}")
desc(P.weigh(rows, boot, lim), "box (reproduction)")
for k in (1, 2):
    sel = rows[((rows.distance_modulus - MU606).abs() <= k * S606) & ((rows.extinction_ebv - E68).abs() <= k * S68)]
    desc(P.weigh(sel, boot, lim), f"hard {k}-sigma window mu606 & E68")
desc(gauss(rows, lambda d: np.exp(-0.5 * (((d.distance_modulus - MU606) / S606) ** 2 + ((d.extinction_ebv - E68) / S68) ** 2))), "Gauss N(mu606 13.881,0.070) x N(E68 0.120,0.013)")
desc(gauss(rows, lambda d: np.exp(-0.5 * ((d.distance_modulus - R * d.extinction_ebv - MU0) / SMU0) ** 2)), "Gauss mu0 N(13.56, 0.06), E free")
desc(gauss(rows, lambda d: np.exp(-0.5 * ((d.extinction_ebv - E68) / S68) ** 2)), "Gauss E68 N(0.120, 0.013), mu free")
