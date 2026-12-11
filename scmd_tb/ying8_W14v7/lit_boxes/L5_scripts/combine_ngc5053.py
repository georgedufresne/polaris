"""NGC 5053: combine isochrone-independent distances, recompute BV21's literature mean without the M53 duplicates,
and read the age-distance relation from our strict posterior. Login-node, seconds.
Usage: python -I combine_ngc5053.py <posterior_weights.csv>"""
import sys
import numpy as np
import pandas as pd

R = 2.68          # A606/E68 (L0_conversions.json)
E68_PER_EBV = 1.06


def wmean(v, s):
    v, s = np.asarray(v, float), np.asarray(s, float)
    w = 1 / s**2
    m = np.sum(w * v) / w.sum()
    e = 1 / np.sqrt(w.sum())
    chi2 = np.sum(w * (v - m) ** 2)
    dof = len(v) - 1
    rc = chi2 / dof if dof > 0 else 0
    return m, e, chi2, dof, e * max(1, np.sqrt(rc))


print("== 1. BV21 literature list (distab.tex l.330-358), simple weighted means, error floor 0.07 (BV21 rule)")
bv = [("Ferraro99 ZAHB", 16.18, .07), ("Cassisi01 RRL", 16.10, .05), ("Nemec04 RRL", 16.04, .04),
      ("Bono07 RRL", 16.12, .13), ("Sarajedini07 CMD", 16.22, None), ("Dekany09 RRL [M53 dup]", 16.31, .04),
      ("ArellanoFerro11 RRL [M53 dup]", 16.32, .05), ("Dotter10 CMD", 16.28, None), ("Paust10 CMD", 16.16, None),
      ("CohenSarajedini12 SD", 16.54, None), ("VdB13 CMD", 16.20, None), ("Dambis14 RRL", 16.13, .16),
      ("Chaboyer17 SD", 16.48, .10), ("OMalley17 CMD", 16.28, .10), ("WK17 CMD", 16.17, .01),
      ("Hernitschek19 RRL", 16.11, .03), ("Cerny20 HB/DEB", 16.19, .10), ("Valcin20 CMD", 16.25, .01),
      ("Bhardwaj20 RRL [M53 dup]", 16.40, .05)]
v = np.array([b[1] for b in bv]); s = np.array([max(b[2] or .07, .07) for b in bv])
dup = np.array(["dup" in b[0] for b in bv])
for lab, m in [("all 19", np.ones(len(bv), bool)), ("without 3 M53 duplicates", ~dup)]:
    r = wmean(v[m], s[m])
    print("  %-28s N=%2d  mean %.3f +- %.3f (chi2 %.1f/%d)  unweighted mean %.3f median %.3f" %
          (lab, m.sum(), r[0], r[1], r[2], r[3], v[m].mean(), np.median(v[m])))
# with BV21's own subdwarf value 16.28 +- 0.08 added
for lab, m in [("all 19 + BV21 SD", np.ones(len(bv), bool)), ("16 + BV21 SD", ~dup)]:
    r = wmean(np.r_[v[m], 16.28], np.r_[s[m], .08])
    print("  %-28s mean %.3f +- %.3f" % (lab, r[0], r[1]))
print("  shift from removing duplicates (weighted, BV21-style floor): %.3f" %
      (wmean(np.r_[v[~dup], 16.28], np.r_[s[~dup], .08])[0] - wmean(np.r_[v, 16.28], np.r_[s, .08])[0]))

print("\n== 2. Isochrone-independent mu0 by family (each family: value +- family sigma incl. systematic)")
rrl = {"AF2010 Fourier RRab+RRc": 16.12, "AF2024 RRab": 16.15, "AF2024 RRc": 16.11, "Hernitschek19 PS1 PL": 16.11,
       "Li23 Gaia RRab": 16.11, "Li23 Gaia RRc": 16.19, "Muraveva25 Gaia M_G-[Fe/H]": 16.14, "Dambis14 WISE": 16.13,
       "Nemec04 (BV21)": 16.04}
vals = np.array(list(rrl.values()))
print("  RR Lyrae (non-Wesenheit): N=%d median %.3f mean %.3f sd %.3f" % (len(vals), np.median(vals), vals.mean(), vals.std(ddof=1)))
sd = {"BV21 Gaia-EDR3 subdwarf": (16.28, .08), "Chaboyer17 HST-plx MSF (mu606 16.47 - 2.81*0.02)": (16.41, .10),
      "OMalley17 MSF ((m-M)V 16.31 - 3.1*0.02)": (16.25, .10)}
r = wmean([x[0] for x in sd.values()], [x[1] for x in sd.values()])
print("  subdwarf MS fitting: mean %.3f +- %.3f (chi2 %.1f/%d)" % r[:4])
fam = [("RR Lyrae PL/Fourier (Gaia/LMC/HST-plx zero points)", 16.12, .07),
       ("Lengen26 Gaia G_W Leavitt (Gaia-GC-parallax ladder)", 15.94, .08),
       ("subdwarf MS fitting (3, reddening-dependent)", round(r[0], 3), .08),
       ("Cerny20 HB alignment to omega Cen DEB", 16.19, .12)]
for f in fam:
    print("   %-55s %.3f +- %.3f" % f)
variants = {"all 4 families": [0, 1, 2, 3], "without Lengen (BV21/DEB-like scale)": [0, 2, 3],
            "without subdwarfs": [0, 1, 3], "RRL + Lengen only (RR Lyrae, both ladders)": [0, 1]}
for lab, idx in variants.items():
    r = wmean([fam[i][1] for i in idx], [fam[i][2] for i in idx])
    print("  %-45s mean %.3f +- %.3f, chi2 %.1f/%d -> inflated +- %.3f" % (lab, r[0], r[1], r[2], r[3], r[4]))

print("\n== 3. Our strict posterior (W, NGC5053_refined): age vs implied mu0 = mu606 - R*E68")
pw = pd.read_csv(sys.argv[1], usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized", "simulation_id"])
w = pw["P_KS_normalized"].to_numpy(); w = w / w.sum()
a = pw["age_gyr"].to_numpy(); mu = pw["distance_modulus"].to_numpy(); e = pw["extinction_ebv"].to_numpy()
m0 = mu - R * e
print("  N rows %d; weighted mean mu606 %.3f, E68 %.4f, mu0 %.3f, age %.2f +- %.2f" %
      (len(a), np.sum(w * mu), np.sum(w * e), np.sum(w * m0), np.sum(w * a), np.sqrt(np.sum(w * (a - np.sum(w * a)) ** 2))))
X = np.c_[np.ones_like(m0), m0 - 16.2]
beta = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * a))
print("  weighted LS age = %.2f + %.2f (mu0 - 16.2): %.1f Gyr per mag" % (beta[0], beta[1], beta[1]))
for c, sdv in [(16.13, .08), (16.15, .08), (16.20, .08), (16.22, .03)]:
    g = w * np.exp(-0.5 * ((m0 - c) / sdv) ** 2); g /= g.sum()
    am = np.sum(g * a); asd = np.sqrt(np.sum(g * (a - am) ** 2))
    print("  Gaussian mu0 prior N(%.2f, %.2f) reweighting: age %.2f +- %.2f (eff N %.0f)" % (c, sdv, am, asd, 1 / np.sum(g**2)))
for lo, hi in [(15.95, 16.10), (16.10, 16.20), (16.20, 16.30), (16.30, 16.40)]:
    k = (m0 >= lo) & (m0 < hi)
    if k.any():
        ww = w[k] / w[k].sum()
        print("  mu0 in [%.2f,%.2f): weight %.3f, age %.2f, rows %d" % (lo, hi, w[k].sum(), np.sum(ww * a[k]), k.sum()))
print("  weight with mu606 <= 16.105 (grid bottom 16.10): %.3f; >= 16.395: %.3f; E68 <= 0.0005: %.3f" %
      (w[mu <= 16.105].sum(), w[mu >= 16.395].sum(), w[e <= 0.0005].sum()))
