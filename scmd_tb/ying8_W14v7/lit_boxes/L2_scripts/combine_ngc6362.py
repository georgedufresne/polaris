"""Combine isochrone-independent true distance moduli for NGC 6362 (values from L2_NGC6362.md, Sect. A1-A8).
Reddening-dependent inputs are put on E(B-V) = 0.070 (see B4) with their own dmu0/dE."""
import numpy as np
E = 0.070
rows = [  # name, mu0 at its own E, sigma_total, E_own, dmu0/dE
    ("EB Kaluzny+2015 (m-M)_V 14.74 - 3.1*0.075", 14.508, np.hypot(0.04, 0.05), 0.075, -0.6),
    ("Gaia DR3 parallax Cruz Reyes+2024 130.76+-10.38 muas", 5*np.log10(1e5/130.76), 0.17, None, 0),
    ("Gaia+HST kinematic BV21 (14.437+-0.12, 14.438+-0.10; correlated)", 14.44, 0.10, None, 0),
    ("RR Lyrae: Fourier/LMC (AF18 14.50/14.52 @0.063) vs Gaia scale (Lengen 14.32, Li 14.29, Oliveira 14.26-14.29)", 14.40, 0.12, None, 0),
    ("Cerny+2020 HB alignment, omega Cen DEB zero point", 14.47, np.hypot(0.04, 0.10), 0.08, -3.1 * 0.5),
    ("SX Phe AF18 (CS12 PL) 8.07+-0.44 kpc @0.063", 14.534, 0.15, 0.063, -3.1),
    ("Subdwarfs: BV21 Gaia EDR3 14.42+-0.08; O'Malley 14.54+-0.19", 14.44, 0.075, None, 0),
]
mu, sg, lab = [], [], []
for n, m, s, e0, d in rows:
    m2 = m + (d * (E - e0) if e0 is not None else 0.0)
    mu.append(m2); sg.append(s); lab.append(n)
    print("%-100s %.3f -> %.3f +- %.3f" % (n, m, m2, s))
mu, sg = np.array(mu), np.array(sg)
w = 1 / sg**2
m = np.sum(w * mu) / w.sum(); e = w.sum() ** -0.5
chi2r = np.sum(w * (mu - m) ** 2) / (len(mu) - 1)
print("weighted mean %.3f +- %.3f (formal), chi2_r %.2f, unweighted mean %.3f, sd %.3f, median %.3f" % (m, e, chi2r, mu.mean(), mu.std(ddof=1), np.median(mu)))
# realistic: formal * sqrt(max(1,chi2r)) (+) 0.05 common systematic (EB Teff scale / RRL scale / parallax zero point)
tot = np.hypot(e * np.sqrt(max(1, chi2r)), 0.05)
print("recommended mu0 = %.3f +- %.3f" % (m, tot))
# leave-one-out
for i in range(len(mu)):
    k = np.arange(len(mu)) != i
    print("  without %-40s %.3f" % (lab[i][:40], np.sum(w[k] * mu[k]) / w[k].sum()))
# alternative: Gaia-RRL scale instead of mid
mu2 = mu.copy(); mu2[3] = 14.30; sg2 = sg.copy(); sg2[3] = 0.05
w2 = 1 / sg2**2; print("with RRL = Gaia scale 14.30+-0.05: %.3f" % (np.sum(w2 * mu2) / w2.sum()))
mu2[3] = 14.49; print("with RRL = Fourier/LMC 14.49+-0.05: %.3f" % (np.sum(w2 * mu2) / w2.sum()))
