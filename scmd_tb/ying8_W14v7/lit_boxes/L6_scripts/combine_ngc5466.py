"""NGC 5466: combine isochrone-independent distances, recompute BV21's literature mean without the entries that are
not measurements (Jeon 2004 and Fekadu 2007 adopt Harris 1996; Beccari 2013 adopts Ferraro 1999), and read the
age-distance relation from our strict posterior. Login-node, seconds. Same method as L5_scripts/combine_ngc5053.py.
Usage: python -I combine_ngc5466.py <posterior_weights.csv>"""
import sys
import numpy as np
import pandas as pd

R = 2.68          # A606/E68 (L0_conversions.json)
E68_PER_EBV = 1.06
A606_PER_EBV = 2.84
EBV = 0.015       # recommended (SF11 at the ACS field)


def wmean(v, s):
    v, s = np.asarray(v, float), np.asarray(s, float)
    w = 1 / s**2
    m = np.sum(w * v) / w.sum()
    e = 1 / np.sqrt(w.sum())
    chi2 = np.sum(w * (v - m) ** 2)
    dof = len(v) - 1
    rc = chi2 / dof if dof > 0 else 0
    return m, e, chi2, dof, e * max(1, np.sqrt(rc))


print("== 1. BV21 literature list (distab.tex l.428-447), weighted means, error floor 0.07 (BV21 rule)")
bv = [("Ferraro99 ZAHB", 16.14, .10), ("Cassisi01 RRL (pulsation)", 16.05, .03), ("DiCriscienzo04 RRL (pulsation)", 16.08, .10),
      ("Jeon04 SX Phe [adopts Harris]", 16.00, .06), ("Bono07 RRL (PA theory)", 16.12, .10),
      ("Fekadu07 CMD [adopts Harris]", 16.00, .10), ("Sarajedini07 CMD", 16.03, None), ("ArellanoFerro08 RRL", 16.02, .09),
      ("Dotter10 CMD", 16.08, None), ("Paust10 CMD", 16.00, None), ("CohenSarajedini12 SD", 16.37, None),
      ("VdB13 ZAHB", 16.02, None), ("Beccari13 CMD [adopts Ferraro99]", 16.16, None), ("Dambis14 RRL WISE", 16.01, .16),
      ("Chaboyer17 SD", 16.30, .10), ("OMalley17 MSF", 16.16, .10), ("WK17 CMD", 15.94, .02),
      ("Hernitschek19 RRL", 15.99, .02), ("Cerny20 HB/DEB", 15.98, .10), ("Valcin20 CMD", 16.08, .01)]
v = np.array([b[1] for b in bv]); s = np.array([max(b[2] or .07, .07) for b in bv])
circ = np.array(["adopts" in b[0] for b in bv])
model = np.array([any(k in b[0] for k in ["CMD", "ZAHB", "pulsation", "theory", "MSF"]) for b in bv]) & ~circ
for lab, m in [("all 20", np.ones(len(bv), bool)), ("without 3 non-measurements", ~circ),
               ("empirical only (no CMD/ZAHB/pulsation-theory, no non-measurements)", ~circ & ~model)]:
    r = wmean(v[m], s[m])
    print("  %-66s N=%2d mean %.3f +- %.3f (chi2 %.1f/%d) unweighted %.3f median %.3f" %
          (lab, m.sum(), r[0], r[1], r[2], r[3], v[m].mean(), np.median(v[m])))
for lab, m in [("all 20 + BV21 SD 15.99", np.ones(len(bv), bool)), ("17 + BV21 SD", ~circ)]:
    r = wmean(np.r_[v[m], 15.99], np.r_[s[m], .08])
    print("  %-30s mean %.3f +- %.3f" % (lab, r[0], r[1]))

print("\n== 2. Isochrone-independent mu0 by family")
# value as published, and corrected to E(B-V)=0.015 where the paper assumed E(B-V)=0 (V band: -3.1 dE; Gaia G: -2.7 dE)
rrl = {"AF2008 Fourier RRab+RRc (E=0)": (16.02, -3.1 * EBV), "AF2024 RRab (E=0)": (16.10, -3.1 * EBV),
       "AF2024 RRc (E=0)": (16.02, -3.1 * EBV), "Hernitschek19 PS1 PL (SFD)": (15.99, 0.0),
       "Li23 Gaia RRab (SFD)": (15.98, 0.0), "Li23 Gaia RRc (SFD)": (15.92, 0.0),
       "Muraveva25 Gaia M_G-[Fe/H] (E=0)": (15.98, -2.7 * EBV), "Dambis14 WISE (BV21 only)": (16.01, 0.0)}
v0 = np.array([x[0] for x in rrl.values()]); v1 = v0 + np.array([x[1] for x in rrl.values()])
for k, (a, b) in rrl.items():
    print("   %-36s %.3f -> %.3f at E(B-V) %.3f" % (k, a, a + b, EBV))
print("  RR Lyrae as published: N=%d median %.3f mean %.3f sd %.3f" % (len(v0), np.median(v0), v0.mean(), v0.std(ddof=1)))
print("  RR Lyrae at E(B-V)=0.015: median %.3f mean %.3f sd %.3f" % (np.median(v1), v1.mean(), v1.std(ddof=1)))
sd = {"BV21 Gaia-EDR3 subdwarf": (15.99, .08), "Chaboyer17 (mu606 16.24 - 2.81*0.02)": (16.18, .10),
      "OMalley17 ((m-M)V 16.16 - 3.1*0.02)": (16.10, .10)}
rs = wmean([x[0] for x in sd.values()], [x[1] for x in sd.values()])
print("  subdwarf MS fitting: mean %.3f +- %.3f (chi2 %.1f/%d) inflated %.3f" % (rs[0], rs[1], rs[2], rs[3], rs[4]))
rrl_c = round(float(np.median(v1)), 3)
fam = [("RR Lyrae PL/Fourier (Gaia/LMC/HST-plx zero points), E(B-V) 0.015", rrl_c, .07),
       ("Lengen26 Gaia G_W Leavitt (Gaia-GC-parallax ladder)", 15.766, .08),
       ("subdwarf MS fitting (3)", round(rs[0], 3), .08),
       ("Cerny20 HB alignment to omega Cen DEB", 15.98, .12),
       ("Gaia DR3 cluster parallax (Cruz Reyes 2024 0.0600+-0.0107 mas)", 16.11, .39)]
for f in fam:
    print("   %-66s %.3f +- %.3f" % f)
variants = {"all 5 families": [0, 1, 2, 3, 4], "without Lengen": [0, 2, 3, 4],
            "without subdwarfs": [0, 1, 3, 4], "RRL + Lengen only": [0, 1]}
for lab, idx in variants.items():
    r = wmean([fam[i][1] for i in idx], [fam[i][2] for i in idx])
    print("  %-25s mean %.3f +- %.3f, chi2 %.1f/%d -> inflated +- %.3f" % (lab, r[0], r[1], r[2], r[3], r[4]))

print("\n== 3. Our strict posterior (W, NGC5466_refined): age vs implied mu0 = mu606 - R*E68")
pw = pd.read_csv(sys.argv[1], usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
w = pw["P_KS_normalized"].to_numpy(); w = w / w.sum()
a = pw["age_gyr"].to_numpy(); mu = pw["distance_modulus"].to_numpy(); e = pw["extinction_ebv"].to_numpy()
m0 = mu - R * e
am0 = np.sum(w * a)
print("  N rows %d; weighted mean mu606 %.3f, E68 %.4f, mu0 %.3f, age %.2f +- %.2f" %
      (len(a), np.sum(w * mu), np.sum(w * e), np.sum(w * m0), am0, np.sqrt(np.sum(w * (a - am0) ** 2))))
X = np.c_[np.ones_like(m0), m0 - 16.0]
beta = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * a))
print("  weighted LS age = %.2f + %.2f (mu0 - 16.0): %.1f Gyr per mag" % (beta[0], beta[1], beta[1]))
for c, sdv in [(15.97, .08), (15.99, .08), (16.02, .08), (16.037, .022), (15.90, .08)]:
    g = w * np.exp(-0.5 * ((m0 - c) / sdv) ** 2); g /= g.sum()
    am = np.sum(g * a); asd = np.sqrt(np.sum(g * (a - am) ** 2))
    print("  Gaussian mu0 prior N(%.3f, %.3f): age %.2f +- %.2f (eff N %.0f)" % (c, sdv, am, asd, 1 / np.sum(g**2)))
# joint prior on mu0 and E68
for c, sdv, ec, esd in [(15.99, .08, 0.016, 0.005)]:
    g = w * np.exp(-0.5 * ((m0 - c) / sdv) ** 2) * np.exp(-0.5 * ((e - ec) / esd) ** 2); g /= g.sum()
    am = np.sum(g * a); asd = np.sqrt(np.sum(g * (a - am) ** 2))
    print("  joint prior mu0 N(%.2f,%.2f) x E68 N(%.3f,%.3f): age %.2f +- %.2f (eff N %.0f)" % (c, sdv, ec, esd, am, asd, 1 / np.sum(g**2)))
for lo, hi in [(15.85, 15.95), (15.95, 16.00), (16.00, 16.05), (16.05, 16.10), (16.10, 16.15), (16.15, 16.20), (16.20, 16.30)]:
    k = (m0 >= lo) & (m0 < hi)
    if k.any():
        ww = w[k] / w[k].sum()
        print("  mu0 in [%.2f,%.2f): weight %.3f, age %.2f, rows %d" % (lo, hi, w[k].sum(), np.sum(ww * a[k]), k.sum()))
print("  weight mu606 <= 15.955: %.3f; >= 16.245: %.3f; E68 <= 0.0005: %.3f; E68 >= 0.0295: %.3f" %
      (w[mu <= 15.955].sum(), w[mu >= 16.245].sum(), w[e <= 0.0005].sum(), w[e >= 0.0295].sum()))
print("  grid ranges in weights file: mu606 %.3f-%.3f, E68 %.3f-%.3f, age %.1f-%.1f" % (mu.min(), mu.max(), e.min(), e.max(), a.min(), a.max()))
