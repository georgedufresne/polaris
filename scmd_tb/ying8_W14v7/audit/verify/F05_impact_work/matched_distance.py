"""F05 impact: strict posterior (own re-implementation, as verify/F05_work/f05_check.py) of each fit, restricted to
(a) the production box, (b) |mu0 - mu0_BV21| <= 0.05, (c) |mu0 - mu0_YingT7| <= 0.05, (d) Ying's T7 cell window
|mu - mu_T7| <= 0.03 & |E - E_T7| <= 0.01 (R = 2.815, mu0 = mu - R E). Restriction applied before the best-cell-per-(run,age) step."""
import json, sys, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
R = 2.815
BV = {"M15": 10.709, "47Tuc": 4.521, "NGC4147": 18.535, "NGC5053": 17.537, "NGC5466": 16.120,
      "NGC6362": 7.649, "M55": 5.348, "M30": 8.458}
T7 = {"M15": (15.49, .08, 13.39), "M30": (14.81, .03, 12.57), "M55": (14.03, .10, 12.22), "NGC4147": (16.48, .01, 12.48),
      "NGC5053": (16.25, .01, 13.14), "NGC5466": (16.14, .02, 11.82), "47Tuc": (13.40, .02, 11.76), "NGC6362": (14.69, .06, 11.61)}
S = "/dartfs-hpc/scratch/f007058/scmd_tb"; Y = f"{S}/ying8_W14v7/fits"
FITS = [  # label, dir, limits, cluster, box (mu_lo, mu_hi, E_lo, E_hi) or None
 ("M15_W_grid", f"{S}/m15_final_W14v7_1000_refined", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", "M15", None),
 ("M15_DSEP4_grid", f"{S}/m15_final_mc_refined", f"{S}/m15_final_mc/m15_age_limits_d4mc.json", "M15", None),
 ("M15_yingiso", f"{S}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json", "M15", None),
 ("47Tuc_W_D17", f"{S}/tuc_final_W14v7_refined", f"{S}/tuc_final_W14v7/tuc_age_limits_W14v7.json", "47Tuc", (13.15, 13.45, 0, .05)),
 ("47Tuc_DSEP4_D17", f"{S}/tuc_final_mc_refined", f"{S}/tuc_final_mc/tuc_age_limits_d4mc.json", "47Tuc", (13.15, 13.45, 0, .05)),
] + [(f"{c}_W", f"{Y}/{c}_refined", f"{Y}/{c}/age_limits.json", c, None) for c in ("NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30")] \
  + [("NGC4147_yingiso", f"{Y}/NGC4147_yingiso_refined", f"{Y}/NGC4147_yingiso/age_limits.json", "NGC4147", None)]
def st(df):
    if len(df) == 0: return None
    p = df.w.values/df.w.sum(); a = df.age_gyr.values; m = (p*a).sum()
    return dict(age=round(m, 2), sd=round(float(np.sqrt((p*(a-m)**2).sum())), 2), runs=int(df.simulation_id.nunique()),
                mu0=round(float(np.sum(p*(df.distance_modulus - R*df.extinction_ebv))), 3), E=round(float(np.sum(p*df.extinction_ebv)), 4))
out = {}
for lab, d, lf, c, box in FITS:
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    lim = {int(k): v for k, v in json.load(open(lf)).items()}
    r = r[r.age_gyr < r.simulation_id.map(lim) - 1e-6]
    if box: r = r[(r.distance_modulus >= box[0]-1e-6) & (r.distance_modulus <= box[1]+1e-6) & (r.extinction_ebv >= box[2]-1e-6) & (r.extinction_ebv <= box[3]+1e-6)]
    b = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    cut = b.mean() + 3*b.std(); kde = gaussian_kde(b, bw_method="scott")
    r = r[r.ks_statistic <= cut].copy(); r["w"] = kde(r.ks_statistic.values)
    r["mu0"] = r.distance_modulus - R*r.extinction_ebv
    mT, eT, aT = T7[c]; m0B = 5*np.log10(BV[c]*1e3) - 5; m0Y = mT - R*eT
    res = {"cut": round(cut, 4), "mu0_BV21": round(m0B, 3), "mu0_YingT7": round(m0Y, 3), "Ying_age": aT}
    for k, sel in (("box", np.ones(len(r), bool)), ("BV21", (r.mu0 - m0B).abs() <= .05), ("YingT7_mu0", (r.mu0 - m0Y).abs() <= .05),
                   ("YingT7_cell", ((r.distance_modulus - mT).abs() <= .03 + 1e-9) & ((r.extinction_ebv - eT).abs() <= .01 + 1e-9))):
        rr = r[sel]
        bb = rr.loc[rr.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()] if len(rr) else rr
        res[k] = st(bb)
    out[lab] = res
    print(lab, json.dumps(res), flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
