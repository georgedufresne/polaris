"""Combine isochrone-independent NGC 4147 true distance moduli and convert to the sCMD grid convention.
Each entry: (label, mu0, sigma_total). sigma_total = stat (+) calibration/zero-point systematic, as argued in L1_NGC4147.md."""
import numpy as np

entries = [
    # label, mu0, total sigma
    ("Arellano Ferro+2018 RRc Fourier (Kovacs98 cal.)", 16.400, np.hypot(0.022, 0.07)),
    ("Cerny+2020 HB alignment, omega Cen DEB zero point", 16.37, np.hypot(0.036, 0.11)),
    ("BV21 Gaia-EDR3 subdwarf MS fit", 16.270, 0.080),
    ("Hernitschek+2019 PS1 PL (1 RRab)", 16.34, 0.12),
    ("Arellano Ferro+2004 RR Lyrae (via BV21)", 16.13, 0.12),
    ("Lengen+2026 Gaia-parallax-anchored G_W Leavitt law", 16.185, np.hypot(0.033, 0.04)),
]
def wmean(rows):
    mu = np.array([r[1] for r in rows]); s = np.array([r[2] for r in rows])
    w = 1 / s**2
    m = np.sum(w * mu) / w.sum(); e = 1 / np.sqrt(w.sum())
    chi2r = np.sum((mu - m)**2 * w) / (len(mu) - 1)
    return m, e, chi2r, mu.std(ddof=1)
for lab, rows in [("all 6", entries), ("without Lengen (BV21/EB-consistent scale)", entries[:5]),
                  ("without Lengen and AF2004", entries[:4])]:
    m, e, c, sd = wmean(rows)
    print("%-45s mean %.3f  formal %.3f  chi2_r %.2f  -> inflated %.3f   unweighted sd %.3f" % (lab, m, e, c, e * np.sqrt(max(c, 1)), sd))

# recommended values (set in the report): mu0, sd; E(B-V), sd
mu0, smu = 16.30, 0.08
ebv, sebv = 0.020, 0.005
for name, a606, e68 in [("MIST/CCM89 (A3 F3)", 2.885, 1.025), ("Sirianni 2005", 2.809, 0.984), ("SF11 Table 6 (per SFD E)", 2.471, 0.945)]:
    mu606 = mu0 + a606 * ebv; E68 = e68 * ebv
    s606 = np.hypot(smu, a606 * sebv)
    print("%-26s mu606 = %.3f +- %.3f   E68 = %.4f +- %.4f" % (name, mu606, s606, E68, e68 * sebv))
# comparison values on our scale
R = 2.815
for lab, mu, E in [("Ying T7", 16.48, 0.01), ("Dotter 2010", 16.498, 0.018), ("our W posterior", 16.392, 0.008), ("our Ying-iso posterior", 16.469, 0.010)]:
    print("%-24s mu606 %.3f E68 %.3f -> implied mu0 %.3f  (minus recommended %.3f = %+.2f sigma)" % (lab, mu, E, mu - R * E, mu0, (mu - R * E - mu0) / smu))
for lab, m in [("BV21", 16.340), ("Lengen", 16.185), ("Harris (m-M)_V-3.1E", 16.43)]:
    print("%-24s mu0 %.3f -> mu606 %.3f" % (lab, m, m + 2.885 * ebv))
