"""F05: (a) Table 7 apparent-modulus offsets vs literature mu606 = mu0_BV21 + 2.885 E(B-V) and E offsets;
(b) Ying-iso fits restricted to BOTH |mu0-BV21|<=0.05 and |E - E68_lit|<=0.015 (Harris, SFDx0.86)."""
import json, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
BV = {"M15": 10.709, "47Tuc": 4.521, "NGC4147": 18.535, "NGC5053": 17.537, "NGC5466": 16.120, "NGC6362": 7.649, "M55": 5.348, "M30": 8.458}
EBV = {"M15": (0.10, 0.1093), "47Tuc": (0.04, 0.0324), "NGC4147": (0.02, 0.0257), "NGC5053": (0.01, 0.0174), "NGC5466": (0.00, 0.0171),
       "NGC6362": (0.09, 0.0751), "M55": (0.08, 0.1358), "M30": (0.03, 0.0514)}
T7 = {"M15": (15.49, .08), "M30": (14.81, .03), "M55": (14.03, .10), "NGC4147": (16.48, .01), "NGC5053": (16.25, .01),
      "NGC5466": (16.14, .02), "47Tuc": (13.40, .02), "NGC6362": (14.69, .06)}
print("cluster  T7mu-mu606(H)  T7mu-mu606(SFD)  T7E-E68(H)  T7E-E68(SFD)")
for c,(mu,e) in T7.items():
    m0 = 5*np.log10(BV[c]*1e3)-5; h, s = EBV[c][0], 0.86*EBV[c][1]
    print(f"{c:8s} {mu-(m0+2.885*h):+.3f} {mu-(m0+2.885*s):+.3f}   {e-1.025*h:+.3f} {e-1.025*s:+.3f}")
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = {"M15": (f"{S}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json"),
        "NGC4147": (f"{S}/ying8_W14v7/fits/NGC4147_yingiso_refined", f"{S}/ying8_W14v7/fits/NGC4147_yingiso/age_limits.json")}
for c,(d,lf) in FITS.items():
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
    lim = {int(k): v for k, v in json.load(open(lf)).items()}; r = r[r.age_gyr < r.simulation_id.map(lim)-1e-6]
    b = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values; cut = b.mean()+3*b.std()
    m0 = 5*np.log10(BV[c]*1e3)-5; mu0 = r.distance_modulus-2.815*r.extinction_ebv
    for tag, eb in (("Harris", EBV[c][0]), ("SFDx0.86", 0.86*EBV[c][1])):
        k = ((mu0-m0).abs() <= 0.05) & ((r.extinction_ebv-1.025*eb).abs() <= 0.015)
        rr = r[k]; p = rr[rr.ks_statistic <= cut].copy()
        msg = f"{c} BV21+-0.05 & E68 {1.025*eb:.3f}+-0.015 ({tag}): {len(rr)} cells scored, min KS {rr.ks_statistic.min():.4f} (cut {cut:.4f}), pass {len(p)}"
        if len(p):
            p["w"] = gaussian_kde(b, bw_method="scott")(p.ks_statistic.values)
            p = p.loc[p.groupby(["simulation_id","age_gyr"]).ks_statistic.idxmin()]; w = p.w/p.w.sum(); a = (w*p.age_gyr).sum()
            msg += f"; age {a:.2f} +- {np.sqrt((w*(p.age_gyr-a)**2).sum()):.2f} ({p.simulation_id.nunique()} runs)"
        print(msg)
