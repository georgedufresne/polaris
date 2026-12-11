"""Weighted combination of isochrone-independent M15 distance moduli (L7). No downloads read."""
import numpy as np
base = [  # name, mu0, sigma used (stat+sys, inflated as explained)
 ("Bhardwaj+2021 RRL NIR PLZ (adopted)", 15.196, np.hypot(0.026, 0.039)),
 ("Bhardwaj+2021 T2Cep PLR_Ks (LMC DEB anchor)", 15.18, np.hypot(0.04, 0.04)),
 ("HST kinematic (BV21/Watkins15; +3% scale sys)", 15.08, np.hypot(0.062, 0.065)),
 ("Gaia EDR3/DR3 cluster parallax (VB21/CruzReyes)", 15.15, 0.24),
 ("Li+2023 Gaia DR3 RRL M_G-[Fe/H] (RRab/RRc mean)", 15.18, 0.08),
 ("Muraveva+2025 Gaia G RRL (Garofalo22)", 15.08, 0.08),
 ("Cerny+2020 HB alignment / omega Cen DEB", 15.11, 0.10),
 ("Lengen+2026 Gaia-anchored G_W Leavitt law", 14.875, np.hypot(0.023, 0.10)),
]
def comb(rows, lab):
    m = np.array([r[1] for r in rows]); s = np.array([r[2] for r in rows]); w = 1/s**2
    mu = np.sum(w*m)/w.sum(); e = 1/np.sqrt(w.sum()); chi2 = np.sum(w*(m-mu)**2); dof = len(m)-1
    print("%-58s N=%d mu0 %.3f +- %.3f  chi2_r %.2f -> err x sqrt(chi2_r) %.3f  unweighted mean %.3f sd %.3f" %
          (lab, len(m), mu, e, chi2/dof, e*np.sqrt(max(1, chi2/dof)), m.mean(), m.std(ddof=1)))
for r in base: print("   %-55s %.3f +- %.3f" % r)
comb(base, "all 8")
comb([r for r in base if not r[0].startswith("Lengen")], "without Lengen")
comb([r for r in base if not r[0].startswith(("Lengen", "HST"))], "without Lengen and kinematic")
comb(base + [("Arellano Ferro 2024 Fourier RRab", 14.87, 0.12)], "all 8 + Fourier RRL")
comb(base + [("BV21 Gaia subdwarf", 15.13, 0.08), ("Chaboyer+17", 15.47, 0.12), ("O'Malley+17", 15.35, 0.12), ("Reid97", 15.38, 0.12)],
     "all 8 + subdwarf fits")
comb([r for r in base if not r[0].startswith("Lengen")] + [("Hernitschek+19 (circular)", 15.22, 0.05)], "w/o Lengen + Hernitschek")
