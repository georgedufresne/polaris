"""NGC 6362 W fit under the L2 literature priors (read-only on the fit; frozen posterior.weigh for the box rule).
Same production rule as audit/A3_scripts/distance_prior_test_v2.py (box, age limits, KS <= null mean + 3 sd, null-KDE
weights, best cell per (run, age)); 'gauss' multiplies the KDE weight by Gaussian priors before picking the best cell."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P  # noqa: E402
D = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC6362_refined"
LIM = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC6362/age_limits.json"
R, MU0, SMU0, E0, SE0 = 2.68, 14.46, 0.07, 0.071, 0.011
rows = pd.read_csv(f"{D}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
lim_age = {int(k): v for k, v in json.load(open(LIM)).items()}
rows = rows[rows.age_gyr < rows.simulation_id.map(lim_age) - 1e-6]
rows = rows[(rows.distance_modulus >= 14.4 - 1e-6) & (rows.distance_modulus <= 14.8 + 1e-6) & (rows.extinction_ebv >= 0.05 - 1e-6) & (rows.extinction_ebv <= 0.10 + 1e-6)]
boot = pd.read_csv(f"{D}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
lim = boot.mean() + 3 * boot.std()
def desc(w, tag):
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = w.age_gyr.values; m = np.sum(p * a)
    mu, e = w.distance_modulus.values, w.extinction_ebv.values
    print(f"{tag:42s} age {m:.2f} +- {np.sqrt(np.sum(p*(a-m)**2)):.2f} ({w.simulation_id.nunique()} runs) mu {np.sum(p*mu):.3f} E {np.sum(p*e):.4f} mu0 {np.sum(p*(mu-R*e)):.3f}")
desc(P.weigh(rows, boot, lim), "box (reproduction)")
def gauss(useE):
    df = rows[rows.ks_statistic <= lim].copy()
    df["dens"] = gaussian_kde(boot, bw_method="scott")(df.ks_statistic.values)
    pr = np.exp(-0.5 * ((df.distance_modulus - R * df.extinction_ebv - MU0) / SMU0) ** 2)
    if useE: pr *= np.exp(-0.5 * ((df.extinction_ebv - E0) / SE0) ** 2)
    df["prod"] = df.dens * pr
    df = df.loc[df.groupby(["simulation_id", "age_gyr"])["prod"].idxmax()]
    df["P_KS_normalized"] = df["prod"] / df["prod"].sum()
    return df
desc(gauss(False), f"gauss mu0 N({MU0},{SMU0})")
desc(gauss(True), f"gauss mu0 N({MU0},{SMU0}) x E68 N({E0},{SE0})")
mu0c = rows.distance_modulus - R * rows.extinction_ebv
desc(P.weigh(rows[(mu0c - MU0).abs() <= 0.07], boot, lim), "|mu0 - 14.46| <= 0.07")
