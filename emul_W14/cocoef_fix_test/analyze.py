#!/usr/bin/env python3
"""cocoef_fix_test: effect of the Blouin SD/WD sum (original DSEP4 / Catherine's dsep3) vs the mean (fixed) on RGB tracks.
Reads the last model (Monte Carlo stop at log(L_3a/L) = -1.9, just past the RGB tip) and the track at fixed log L.
Columns of the DSEP iso_m* files: age, log Teff, log g, log L, log R, Y_c, Z_c, (Z/X)_s, L_H, L_He, M_He_core, M_CO_core."""
import gzip
import os
import numpy as np
T = "/dartfs-hpc/scratch/f007058/emul_W14/cocoef_fix_test"
CASES = [("30002", 900, "own cocoef 0.159"), ("31002", 900, "cocoef -1"), ("32002", 900, "cocoef +1"),
         ("30056", 1000, "own cocoef -0.944"), ("31056", 1000, "cocoef -1"), ("32056", 1000, "cocoef +1")]


def load(base, sid, mass):
    p = f"{T}/{base}/{sid}/iso_m{mass:04d}.fehT.{sid}.gz"
    if not os.path.exists(p):
        return None
    rows = [l.split() for l in gzip.open(p, "rt") if l.strip() and not l.lstrip().startswith("#")]
    rows = [r for r in rows if len(r) == 12]
    try:
        return np.array(rows, float)
    except ValueError:
        return None


def at_logL(a, L):
    """log Teff and age on the RGB at log L (first upward crossing after the subgiant branch)."""
    rgb = a[a[:, 10] > 0.1]                                     # He core > 0.1 Msun: on the RGB
    k = np.nonzero(rgb[:, 3] >= L)[0]
    if not len(k) or k[0] == 0:
        return np.nan, np.nan
    j = k[0]; f = (L - rgb[j - 1, 3]) / (rgb[j, 3] - rgb[j - 1, 3])
    return rgb[j - 1, 1] + f * (rgb[j, 1] - rgb[j - 1, 1]), rgb[j - 1, 0] + f * (rgb[j, 0] - rgb[j - 1, 0])


print(f"{'set':6s} {'case':18s} {'code':5s} {'tip age Gyr':>11s} {'tip log L':>9s} {'Mc tip':>7s} {'logTeff tip':>11s} "
      f"{'dlogTeff@logL2':>14s} {'dlogTeff@logL3':>14s}")
for sid, m, lab in CASES:
    o, f = load("tracks_orig", sid, m), load("tracks_fix", sid, m)
    for name, a in (("orig", o), ("fix", f)):
        if a is None:
            print(f"{sid:6s} {lab:18s} {name:5s} missing"); continue
        t2 = at_logL(a, 2.0)[0] - (at_logL(o, 2.0)[0] if o is not None else np.nan)
        t3 = at_logL(a, 3.0)[0] - (at_logL(o, 3.0)[0] if o is not None else np.nan)
        print(f"{sid:6s} {lab:18s} {name:5s} {a[-1, 0] / 1e9:11.4f} {a[-1, 3]:9.4f} {a[-1, 10]:7.4f} {a[-1, 1]:11.4f} "
              f"{t2:+14.5f} {t3:+14.5f}")
    if o is not None and f is not None:
        print(f"{'':6s} {'fix - orig':18s} {'':5s} {(f[-1, 0] - o[-1, 0]) / 1e9:+11.4f} {f[-1, 3] - o[-1, 3]:+9.4f} "
              f"{f[-1, 10] - o[-1, 10]:+7.4f} {f[-1, 1] - o[-1, 1]:+11.4f}")
