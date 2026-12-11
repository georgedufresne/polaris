"""Combine isochrone-independent mu0 for M30 (values from L4_M30.md, adjusted to E(B-V)=0.045 where reddening-dependent)."""
import numpy as np
rows = [  # name, mu0 at E=0.045, sigma (stat+sys)
 ("Gaia EDR3/DR3 parallax (0.129 mas: VB21 0.136-0.007; Cruz Reyes 0.131; Gontcharov 0.119)", 14.45, 0.19),
 ("BV21 Gaia kinematic", 14.69, 0.12),
 ("BV21 Gaia EDR3 subdwarf MS fit", 14.68, 0.08),
 ("HST-FGS/TGAS subdwarf MC-isochrone MS fits (Chaboyer17 14.86, O'Malley17 14.71 at E .045; mean)", 14.79, 0.12),
 ("Hipparcos subdwarfs (Carretta00 14.78, Sandquist99 14.71 at E .045; mean)", 14.75, 0.10),
 ("RR Lyrae Fourier + SX Phe (Kains13, 14.60/14.61 at E .03 -> E .045)", 14.555, 0.11),
 ("Empirical HB alignment + omega Cen EB (Cerny20, E .04 -> .045)", 14.51, 0.11),
 ("SkyMapper giants photometric (Huang19, 8.5+-0.5 kpc)", 14.65, 0.13),
]
mu = np.array([r[1] for r in rows]); s = np.array([r[2] for r in rows])
w = 1/s**2; m = np.sum(w*mu)/w.sum(); e = w.sum()**-0.5
chi2 = np.sum(((mu-m)/s)**2); dof = len(mu)-1
print("N=%d weighted mean %.3f +- %.3f  chi2/dof %.2f/%d  -> inflated %.3f" % (len(mu), m, e, chi2, dof, e*max(1, np.sqrt(chi2/dof))))
print("unweighted mean %.3f, median %.3f, sd %.3f, sd/sqrt(N) %.3f" % (mu.mean(), np.median(mu), mu.std(ddof=1), mu.std(ddof=1)/np.sqrt(len(mu))))
for k in [(0,1,2), (2,3,4), (5,6)]:
    sub = list(k); ww = w[sub]; print([rows[i][0][:25] for i in sub], "%.3f" % (np.sum(ww*mu[sub])/ww.sum()))
# without the subdwarf cluster
idx=[0,1,2,5,6,7]; ww=w[idx]; print("no HST/Hipparcos subdwarfs: %.3f +- %.3f" % (np.sum(ww*mu[idx])/ww.sum(), ww.sum()**-0.5))
# geometric only
idx=[0,1]; ww=w[idx]; print("geometric only (plx+kin): %.3f +- %.3f" % (np.sum(ww*mu[idx])/ww.sum(), ww.sum()**-0.5))
# conversions
for mu0, ebv in [(m, 0.045), (14.636, 0.045), (14.636, 0.03), (m, 0.03)]:
    print("mu0 %.3f E(B-V) %.3f -> mu606 %.3f (A606 2.84) E68 %.3f" % (mu0, ebv, mu0+2.84*ebv, 1.06*ebv))
