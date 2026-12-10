"""F06 impact, bounded version: predicted age shift if the box were widened by D (mu) / DE (E floor > 0 only),
using the truncated-normal marginal fits of extrap.py (mu, E) and the weighted linear age regression.
Shift = b*(<mu>_new - <mu>) + c*(<E>_new - <E>), <x>_new = mean of the fitted normal truncated to the widened box.
Also applied to Ying's own 2D-KS result files (Gaussian rule s=0.003 that reproduces his Table 7)."""
import sys, json, numpy as np, pandas as pd
from scipy.stats import truncnorm
sys.argv = ["x"]; exec(open("extrap.py").read().split("rows = []")[0])  # FITS, trunc_fit
def tmean(m, s, lo, hi):
    return truncnorm.mean((lo-m)/s, (hi-m)/s, loc=m, scale=s)
def analyse(name, a, mu, E, w, ml, mh, el, eh, smu, sE, widen_E):
    X = np.c_[np.ones_like(mu), mu-np.sum(w*mu), E-np.sum(w*E)]
    coef = np.linalg.lstsq(X*np.sqrt(w)[:, None], a*np.sqrt(w), rcond=None)[0]
    mm, ms = trunc_fit(mu, w, ml, mh, smu); em, es = trunc_fit(E, w, el, eh, sE)
    am = np.sum(w*a); out = [f"{name:18s} age {am:6.2f} b {coef[1]:7.2f} c {coef[2]:6.1f} | mu fit N({mm:.3f},{ms:.3f}) E fit N({em:.4f},{es:.4f}) |"]
    res = {}
    for D in (0.05, 0.1, 0.2):
        DE = 0.02 if (widen_E and el > 0) else 0.0
        mu_new = tmean(mm, ms, ml-smu/2-D, mh+smu/2+D); E_new = tmean(em, es, max(el-sE/2-DE, -1), eh+sE/2+DE) if DE else np.sum(w*E)
        mu_old = tmean(mm, ms, ml-smu/2, mh+smu/2)
        sh = coef[1]*(mu_new-mu_old) + (coef[2]*(E_new-np.sum(w*E)) if DE else 0)
        res[D] = sh; out.append(f" D{D:.2f}: dmu {mu_new-mu_old:+.3f} dage {sh:+.2f}")
    print(" ".join(out)); return dict(fit=name, age=am, b=coef[1], c=coef[2], mu_fit=mm, s_mu=ms, E_fit=em, s_E=es, **{f"dage_D{k}": v for k, v in res.items()})
rows = []
print("== our strict posteriors (mu widened both sides by D; E floor widened 0.02 only where the floor > 0) ==")
for name, d, v, (ml, mh), (el, eh) in FITS:
    t = pd.read_csv(f"{d}/posterior_{v}/posterior_weights.csv", usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
    w = (t.P_KS_normalized/t.P_KS_normalized.sum()).values
    rows.append(analyse(name, t.age_gyr.values, t.distance_modulus.values, t.extinction_ebv.values, w, ml, mh, el, eh, 0.01, 0.001, True))
print("== Ying's own 2D-KS files, rule weights exp(-0.5((KS-KSmin)/0.003)^2) ==")
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
F = {"Y NGC4147": ("NGC4147/utile/NGC4147_chi2_vorbin.csv", 16.2, 16.5, 0.0, 0.03),
     "Y NGC5053": ("NGC5053/utiles/NGC5053_chi2_2dKS.csv", 16.1, 16.4, 0.0, 0.03),
     "Y NGC5466": ("NGC5466/utiles/NGC5466_chi2_2dKS.csv", 15.95, 16.25, 0.0, 0.03),
     "Y M55": ("M55/utile/M55_2dks_chi2.csv", 13.8, 14.1, 0.08, 0.15),
     "Y M55wide": ("M55/utile/M55_chi2_2dks_wide_range.csv", 13.65, 14.25, 0.045, 0.185),
     "Y M30": ("M30/utile/M30_chi2_2dks.csv", 14.6, 14.9, 0.0, 0.10),
     "Y M15vor": ("M15/utile/M15_vorbin_chi2.csv", 15.3, 15.6, 0.08, 0.15)}
for cl, (f, ml, mh, el, eh) in F.items():
    dd = pd.read_csv(f"{C}/{f}", usecols=["chi2", "age", "dm", "red"]); dd = dd[dd.chi2 < 1]
    w = np.exp(-0.5*((dd.chi2-dd.chi2.min())/0.003)**2).values; k = w > 1e-6; dd = dd[k]; w = w[k]/w[k].sum()
    rows.append(analyse(cl, dd.age.values/1000., dd.dm.values, dd.red.values, w, ml, mh, el, eh, 0.001, 0.0002, True))
pd.DataFrame(rows).to_csv("widen.csv", index=False)
