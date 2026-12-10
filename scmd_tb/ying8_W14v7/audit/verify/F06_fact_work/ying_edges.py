"""F06: Ying's 2D-KS files: edge weights under the Gaussian rule (s=0.003, reproduces his Table 7) and best-1% stats."""
import numpy as np, pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
F = {"NGC4147": ("NGC4147/utile/NGC4147_chi2_vorbin.csv", 16.2, 16.5, 0.0, 0.03),
     "NGC5053": ("NGC5053/utiles/NGC5053_chi2_2dKS.csv", 16.1, 16.4, 0.0, 0.03),
     "NGC5466": ("NGC5466/utiles/NGC5466_chi2_2dKS.csv", 15.95, 16.25, 0.0, 0.03),
     "M55": ("M55/utile/M55_2dks_chi2.csv", 13.8, 14.1, 0.08, 0.15),
     "M55wide": ("M55/utile/M55_chi2_2dks_wide_range.csv", 13.65, 14.25, 0.045, 0.185),
     "M30": ("M30/utile/M30_chi2_2dks.csv", 14.6, 14.9, 0.0, 0.10),
     "M15vor": ("M15/utile/M15_vorbin_chi2.csv", 15.3, 15.6, 0.08, 0.15)}
def wc(x, y, w):
    mx, my = (w*x).sum(), (w*y).sum(); return (w*(x-mx)*(y-my)).sum()/np.sqrt((w*(x-mx)**2).sum()*(w*(y-my)**2).sum())
for cl, (f, ml, mh, el, eh) in F.items():
    d = pd.read_csv(f"{C}/{f}"); d = d[d.chi2 < 1]; d["age"] = d.age/1000.
    for lab, w in (("rule s=0.003", np.exp(-0.5*((d.chi2-d.chi2.min())/0.003)**2)),
                   ("best 1% rows ", (d.chi2 <= d.chi2.quantile(0.01)).astype(float))):
        W = (w/w.sum()).values
        mu, E, a = d.dm.values, d.red.values, d.age.values
        ex = lambda m: W[m].sum()
        print(f"{cl:8s} {lab} n={len(d)} KSmin {d.chi2.min():.4f} age {np.sum(W*a):.2f}+-{np.sqrt(np.sum(W*(a-np.sum(W*a))**2)):.2f} mu {np.sum(W*mu):.3f} E {np.sum(W*E):.4f} | "
              f"mu_top exact {ex(np.abs(mu-mh)<1e-6):.2f} within.01 {ex(mu>mh-0.01):.2f}; mu_bot exact {ex(np.abs(mu-ml)<1e-6):.2f} within.01 {ex(mu<ml+0.01):.2f}; "
              f"E_floor exact {ex(np.abs(E-el)<1e-7):.2f} within.002 {ex(E<el+0.002):.2f}; E_top within.002 {ex(E>eh-0.002):.2f}; corr(age,mu) {wc(a,mu,W):.2f}")
