"""Combine isochrone-independent 47 Tuc true distance moduli (values from L8_47Tuc.md sections 1-3)."""
import numpy as np
def comb(rows, label):
    v = np.array([r[1] for r in rows]); s = np.array([r[2] for r in rows])
    w = 1 / s**2; m = np.sum(w * v) / w.sum(); e = w.sum()**-0.5
    chi2r = np.sum((v - m)**2 * w) / max(len(v) - 1, 1)
    print(f"{label}: N={len(v)} mean {m:.3f} +- {e:.3f} (formal); chi2_r {chi2r:.2f}; inflated {e*max(1,np.sqrt(chi2r)):.3f}; "
          f"unweighted mean {v.mean():.3f}, sd {v.std(ddof=1) if len(v)>1 else 0:.3f}")
    return m, e
# method-level composites (each already includes its own systematic)
methods = [
 ("EB: Thompson20 L 13.290+-0.014, SB 13.27+-0.03; Brogaard17 13.21+-0.067 (same V69); Teff-scale sys ~0.04", 13.27, 0.045),
 ("Gaia SMC-referenced: Maiz Apellaniz21 13.28+-0.03 (EDR3), Chen18 13.24+-0.06 (DR2)", 13.27, 0.035),
 ("Kinematic: BV21 Gaia 13.282+-0.032, BV21 HST 13.288+-0.022, B19 13.242+-0.020, W15 Jeans 13.09+-0.04 -> model sys", 13.26, 0.06),
 ("WD: Woodley12 13.36+-0.06, Hansen13 13.32+-0.09, Zoccali01 13.15+-0.14; WD-mass sys ~0.1", 13.30, 0.10),
 ("Subdwarf: BV21 Gaia EDR3 13.22+-0.08 (Gratton03 13.43, O'Malley17 13.47+-0.20 older)", 13.22, 0.08),
]
for m in methods: print(" ", m)
comb(methods, "all five methods")
comb(methods[:3], "geometric/dynamical only (EB, Gaia, kinematic)")
comb(methods[:2], "EB + Gaia only")
# individual most-precise values, ignoring method systematics (for reference)
indiv = [("Th20 L",13.290,0.014),("Th20 SB",13.266,0.034),("Br17",13.21,0.067),("MA21",13.28,0.03),("Chen18",13.242,0.059),
         ("BV21 kinG",13.282,0.032),("BV21 kinH",13.288,0.022),("B19 kin",13.242,0.020),("W15",13.09,0.042),
         ("Woodley",13.36,0.063),("Hansen",13.32,0.09),("Zoccali",13.15,0.14),("BV21 SD",13.22,0.08),("VB21 plx-0.007",13.24,0.09)]
comb(indiv, "individual values (formal errors)")
comb([r for r in indiv if r[0]!="W15"], "individual, without Watkins15 Jeans")
