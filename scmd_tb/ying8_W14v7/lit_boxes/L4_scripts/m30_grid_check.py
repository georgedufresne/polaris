"""Best KS of the M30 W refined grid near literature points (read-only). Usage: python m30_grid_check.py <combined csv> <bootstrap csv>"""
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1], usecols=["age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"]).rename(columns={"age_gyr": "age", "ks_statistic": "ks"})
b = pd.read_csv(sys.argv[2])
kcol = "ks_statistic"
cut = b[kcol].mean() + 3 * b[kcol].std()
print("rows", len(d), "mu range %.3f-%.3f" % (d.distance_modulus.min(), d.distance_modulus.max()), "E range %.4f-%.4f" % (d.extinction_ebv.min(), d.extinction_ebv.max()))
print("null col", kcol, "mean %.4f sd %.4f cut %.4f" % (b[kcol].mean(), b[kcol].std(), cut), "global best KS %.4f" % d.ks.min())
mu0 = d.distance_modulus - 2.68 * d.extinction_ebv
for lab, m in [("recommended mu606 14.78+-0.08, E68 0.048+-0.011", (abs(d.distance_modulus - 14.78) <= 0.08) & (abs(d.extinction_ebv - 0.048) <= 0.011)),
               ("E68 >= 0.037 (rec - 1 sd), any mu", d.extinction_ebv >= 0.037),
               ("E68 >= 0.026 (rec - 2 sd), any mu", d.extinction_ebv >= 0.026),
               ("mu0 = 14.65+-0.07 (any E)", abs(mu0 - 14.65) <= 0.07),
               ("mu0 14.65+-0.07 and E68 0.026-0.070", (abs(mu0 - 14.65) <= 0.07) & (d.extinction_ebv.between(0.026, 0.070)))]:
    s = d[m]
    if len(s) == 0:
        print(lab, ": no scored cells"); continue
    i = s.ks.idxmin()
    print("%s: N=%d, best KS %.4f (%s) at age %.2f mu %.3f E %.4f; ages passing: %s" % (lab, len(s), s.ks.min(), "PASS" if s.ks.min() <= cut else "fail", s.age[i], s.distance_modulus[i], s.extinction_ebv[i],
          np.round(np.sort(s[s.ks <= cut].age.unique())[[0, -1]], 2) if (s.ks <= cut).any() else "none"))
