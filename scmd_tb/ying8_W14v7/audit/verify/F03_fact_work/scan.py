#!/usr/bin/env python3
"""Shifted-Gaussian scan: weight exp(-0.5((KS-best-c)/s)^2) for c in 0..0.06, s in 0.002..0.01, on NGC 5053 2D-KS and
simple_iso files; distance to the published row in units of published sigmas (age/0.54, FeH/0.11, dm/0.04, red/0.01) plus
age sd mismatch. Tests whether ANY function of the KS (approx. a null-KDE weight peaking above the best) can give the row."""
import numpy as np, pandas as pd, h5py
exec(open("check.py").read().split("print(\"Published")[0])
P = dict(age=13.14, FeH=-2.31, dm=16.25, red=0.01); S = dict(age=0.54, FeH=0.11, dm=0.04, red=0.01)
for fn, cut in (("NGC5053/utiles/NGC5053_chi2_2dKS.csv", True), ("NGC5053/utiles/NGC5053_chi2_simple_iso.csv", False)):
    d, _ = load("NGC5053", fn)
    if cut: d = d[d.chi2 < 1]
    b = d.chi2.min(); res = []
    for c in np.arange(0, 0.0801, 0.002):
        for s in (0.002, 0.003, 0.004, 0.006, 0.01):
            w = np.exp(-0.5 * ((d.chi2 - b - c) / s) ** 2).values; w /= w.sum()
            m = {k: np.nansum(w * d[k].values) for k in P}
            sd = np.sqrt(np.nansum(w * (d.age.values - m["age"]) ** 2))
            dist = np.sqrt(sum(((m[k] - P[k]) / S[k]) ** 2 for k in P))
            res.append((dist, c, s, m["age"], sd, m["FeH"], m["dm"], m["red"]))
    res.sort()
    print(f"== {fn}: 5 closest (dist in published sigmas over age, FeH, dm, red)")
    for r in res[:5]:
        print("  dist %.2f  c %.3f s %.3f  age %.2f+-%.2f FeH %.3f dm %.3f red %.4f" % r)
    print("  min dm over all (c,s):", "%.3f" % min(r[6] for r in res), " max age:", "%.2f" % max(r[3] for r in res))
