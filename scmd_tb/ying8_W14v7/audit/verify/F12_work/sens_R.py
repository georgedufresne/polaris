# F12 sensitivity: implied-mu0 window with R = 2.615 (SF11 Table 6, F99 Rv3.1: A606 2.471, E68 0.945 per E(B-V)_SFD)
# instead of 2.815 (MIST/CCM), and M55/M30/M15 literature windows with SF11-consistent SFD coefficients and E(B-V) 0.115 for M55.
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P
S = "/dartfs-hpc/scratch/f007058/scmd_tb"; Y8 = f"{S}/ying8_W14v7/fits"
FITS = {"M30_W": (f"{Y8}/M30_refined", f"{Y8}/M30/age_limits.json", (14.6, 14.9), (0.0, 0.10), 8.458, 0.0514),
        "M55_W": (f"{Y8}/M55_refined", f"{Y8}/M55/age_limits.json", (13.8, 14.1), (0.08, 0.15), 5.348, 0.1358),
        "M15_W_grid": (f"{S}/m15_final_W14v7_1000_refined", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", (15.15, 15.6), (0.0, 0.12), 10.709, 0.1093),
        "NGC6362_W": (f"{Y8}/NGC6362_refined", f"{Y8}/NGC6362/age_limits.json", (14.4, 14.8), (0.05, 0.10), 7.649, 0.0751)}
def desc(w, tag):
    if w is None or w.empty: return f"   {tag:44s}: no cell passes"
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = w.age_gyr.values; m = (p * a).sum()
    return (f"   {tag:44s}: age {m:6.2f} +- {np.sqrt((p*(a-m)**2).sum()):4.2f} ({len(w)} rows, {w.simulation_id.nunique()} runs) "
            f"E {(p*w.extinction_ebv).sum():.4f} min KS {w.ks_statistic.min():.4f}")
for lab in sys.argv[1:]:
    d, lf, (m0, m1), (e0, e1), dist, sfd = FITS[lab]
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    lim_age = {int(k): v for k, v in json.load(open(lf)).items()}
    r = r[r.age_gyr < r.simulation_id.map(lim_age) - 1e-6]
    r = r[(r.distance_modulus >= m0 - 1e-6) & (r.distance_modulus <= m1 + 1e-6) & (r.extinction_ebv >= e0 - 1e-6) & (r.extinction_ebv <= e1 + 1e-6)]
    boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values; lim = boot.mean() + 3 * boot.std()
    mu0 = 5 * np.log10(dist * 1e3) - 5
    print(f"== {lab}: mu0_BV21 {mu0:.3f}, cut {lim:.4f}")
    for R in (2.815, 2.615):
        k = (r.distance_modulus - R * r.extinction_ebv - mu0).abs() <= 0.05
        print(desc(P.weigh(r[k], boot, lim), f"|mu0-BV21|<=0.05, R={R}"))
    for tag, a606, e68 in (("SFD, SF11 coefs (2.471, 0.945 x SFD)", 2.471 * sfd, 0.945 * sfd),
                           ("E(B-V)=0.115 MIST coefs", 2.885 * 0.115, 1.025 * 0.115)):
        k = ((r.distance_modulus - mu0 - a606).abs() <= 0.05) & ((r.extinction_ebv - e68).abs() <= 0.015)
        print(desc(P.weigh(r[k], boot, lim), f"lit {tag}: mu {mu0+a606:.3f} E {e68:.3f}"))
    # best E per age among passing cells in the BV21 window (R 2.815): does low E go with old age?
    k = (r.distance_modulus - 2.815 * r.extinction_ebv - mu0).abs() <= 0.05
    q = r[k & (r.ks_statistic <= lim)]
    if len(q):
        g = q.groupby(q.age_gyr.round(0)).agg(n=("ks_statistic", "size"), E=("extinction_ebv", "median"), ks=("ks_statistic", "min"))
        print("   passing cells in BV21 window by age: " + "; ".join(f"{int(a)}: n{int(x.n)} E{x.E:.3f} ks{x.ks:.4f}" for a, x in g.iterrows()))
