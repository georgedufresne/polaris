#!/usr/bin/env python3
"""opacity_overshoot_6791_test: effect on NGC 6791 turn-off stars of (a) DSEP4's OPAL Monte Carlo scaling and (b) core
overshoot, the two physics inputs W's training code never applied. Per track: the terminal-age main sequence (central
X < 1e-3) age, log Teff and log L, and log Teff at fixed log L half-way up the main sequence.
Columns of the DSEP iso_m* files: age, log Teff, log g, log L, log R, Y_c, Z_c, (Z/X)_s, L_H, L_He, M_He_core, M_CO_core."""
import gzip
import os
import numpy as np
X = "/dartfs-hpc/scratch/f007058/emul_W14/opacity_overshoot_6791_test"


def load(base, s, m):
    p = f"{X}/{base}/{s}/iso_m{m:04d}.fehT.{s}.gz"
    if not os.path.exists(p):
        return None
    rows = [l.split() for l in gzip.open(p, "rt") if l.strip() and not l.lstrip().startswith("#")]
    try:
        return np.array([r for r in rows if len(r) == 12], float)
    except ValueError:
        return None


def feats(a):
    xc = 1 - a[:, 5] - a[:, 6]
    k = np.nonzero((xc < 1e-3) & (a[:, 0] > 1e8))[0]
    if not len(k):
        return None
    j = k[0]
    ms = a[(a[:, 0] > 3e8) & (np.arange(len(a)) < j)]
    Lmid = 0.5 * (ms[0, 3] + a[j, 3])
    Tmid = np.interp(Lmid, ms[:, 3], ms[:, 1])
    return np.array([a[j, 0] / 1e9, a[j, 1], a[j, 3], Tmid, Lmid])


print(f"{'set':6s} {'mass':5s} {'opalcoef2':>9s} {'ALPHAC':>7s} | {'TAMS age full':>13s} | {'no OPAL scaling: dage':>21s} {'dlogTeff':>9s} {'dlogT(MS)':>9s} | {'no overshoot: dage':>18s} {'dlogTeff':>9s} {'dlogL':>7s}")
for s in open(f"{X}/sets.txt").read().split():
    L = [l.split()[0] for l in open(f"{X}/var/var.{s}")]
    op2, ac = float(L[17]), float(L[8])
    for m in (1000, 1100, 1200):
        f, n, o = load("tracks_full", s, m), load("tracks_noopal", s, m), load("tracks_noov", "3" + s[1:], m)
        F = feats(f) if f is not None else None
        if F is None:
            print(f"{s:6s} {m:5d} full missing"); continue
        out = f"{s:6s} {m:5d} {op2:9.3f} {ac:7.3f} | {F[0]:10.3f} Gyr |"
        N = feats(n) if n is not None else None
        out += (f" {N[0] - F[0]:+9.3f} Gyr ({(N[0] / F[0] - 1) * 100:+5.1f}%) {(N[1] - F[1]) * 1e3:+9.2f} {(N[3] - F[3]) * 1e3:+9.2f} |"
                if N is not None else f" {'missing':>21s} {'':9s} {'':9s} |")
        O = feats(o) if o is not None else None
        out += (f" {O[0] - F[0]:+7.3f} Gyr ({(O[0] / F[0] - 1) * 100:+5.1f}%) {(O[1] - F[1]) * 1e3:+9.2f} {(O[2] - F[2]) * 1e3:+7.2f}"
                if O is not None else "  missing")
        print(out)
print("(log Teff and log L differences in mdex; 'no X' minus full physics)")
