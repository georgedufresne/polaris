"""F05 independent check. (1) Ying 2025 Table 7 implied mu0 vs BV21 for several R = A606/E68.
(2) Own re-implementation (no posterior.weigh) of the strict posterior for Ying-iso fits, restricted to |mu - R E - mu0_BV21|<=W,
   filter applied before (refit) and after (condition) the best-cell-per-(run,age) step; R in {2.615, 2.815}."""
import json, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
BV = {"M15": 10.709, "47Tuc": 4.521, "NGC4147": 18.535, "NGC5053": 17.537, "NGC5466": 16.120,
      "NGC6362": 7.649, "M55": 5.348, "M30": 8.458}
T7 = {"M15": (15.49, .08, .03), "M30": (14.81, .03, .06), "M55": (14.03, .10, .05), "NGC4147": (16.48, .01, .03),
      "NGC5053": (16.25, .01, .04), "NGC5466": (16.14, .02, .06), "47Tuc": (13.40, .02, .05), "NGC6362": (14.69, .06, .06)}
print("cluster  mu0_BV21  T7mu  T7E   off(R=2.615) off(2.815) off(2.86)  T7 sigma_mu")
for c, (mu, e, s) in T7.items():
    m0 = 5*np.log10(BV[c]*1e3) - 5
    print(f"{c:8s} {m0:7.3f} {mu:6.2f} {e:5.2f}  " + "  ".join(f"{mu - R*e - m0:+.3f}" for R in (2.615, 2.815, 2.86)) + f"   {s}")
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = {"M15_yingiso": (f"{S}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json", "M15"),
        "NGC4147_yingiso": (f"{S}/ying8_W14v7/fits/NGC4147_yingiso_refined", f"{S}/ying8_W14v7/fits/NGC4147_yingiso/age_limits.json", "NGC4147")}
def stats(df, w):
    p = w/w.sum(); a = df.age_gyr.values; m = (p*a).sum()
    return f"{m:6.2f} +- {np.sqrt((p*(a-m)**2).sum()):4.2f} ({len(df)} rows, {df.simulation_id.nunique()} runs, mu {np.sum(p*df.distance_modulus):.3f}, E {np.sum(p*df.extinction_ebv):.4f})"
for lab, (d, lf, c) in FITS.items():
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
    lim = {int(k): v for k, v in json.load(open(lf)).items()}
    r = r[r.age_gyr < r.simulation_id.map(lim) - 1e-6]
    b = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    cut = b.mean() + 3*b.std()
    kde = gaussian_kde(b, bw_method="scott")
    r = r[r.ks_statistic <= cut].copy(); r["w"] = kde(r.ks_statistic.values)
    best = r.loc[r.groupby(["simulation_id","age_gyr"]).ks_statistic.idxmin()]
    m0 = 5*np.log10(BV[c]*1e3) - 5
    print(f"== {lab}: cut {cut:.4f}, BV21 mu0 {m0:.3f}")
    print("   production-equivalent:", stats(best, best.w.values))
    for R in (2.615, 2.815):
        for W in (0.05, 0.03, 0.08):
            k = (r.distance_modulus - R*r.extinction_ebv - m0).abs() <= W
            rr = r[k]; bb = rr.loc[rr.groupby(["simulation_id","age_gyr"]).ks_statistic.idxmin()]
            kb = (best.distance_modulus - R*best.extinction_ebv - m0).abs() <= W
            print(f"   R {R} W {W}: refit {stats(bb, bb.w.values)} | condition {stats(best[kb], best[kb].w.values)}")
    # age vs implied mu0 among production rows
    best = best.assign(mu0=best.distance_modulus - 2.815*best.extinction_ebv)
    for lo, hi in ((m0-0.1, m0-0.05), (m0-.05, m0+.05), (m0+.05, m0+.1), (m0+.1, m0+.15), (m0+.15, m0+.3)):
        s = best[(best.mu0 >= lo) & (best.mu0 < hi)]
        if len(s): print(f"   mu0-BV21 [{lo-m0:+.2f},{hi-m0:+.2f}): weight {s.w.sum()/best.w.sum():.3f} age {stats(s, s.w.values)}")
