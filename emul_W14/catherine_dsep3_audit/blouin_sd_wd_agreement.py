#!/usr/bin/env python3
"""Where do Catherine's two Blouin (2020) conductivity tables (condtab21sd.dat, condtab21wd.dat) agree within 10%?
There her mainopac.f (Monte Carlo branch) uses (k_SD + k_WD) * (1 + 0.1 cocoef), the SUM, so the conductive opacity is
doubled; elsewhere it uses the weighted mean k_SD (0.5 + 0.5 c) + k_WD (0.5 - 0.5 c). (2026-12-06)
Tables: lg(thermal conductivity) on 15 Z x 64 lg(rho) x 19 lg(T); opacity ~ T^3 / (rho K), so the opacity test
|k_SD - k_WD| <= 0.1 k_SD is |1 - K_SD/K_WD| <= 0.1."""
import numpy as np
D = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/dsep3/dsepX"


def read(p):
    L = open(p).read().split("\n")[1:]
    out, i = {}, 0
    while i < len(L) and len(out) < 15:
        h = L[i].split()
        if not h:
            i += 1; continue
        Z, T = float(h[0]), np.array(h[1:], float)
        rows = [np.array(L[i + 1 + k].split(), float) for k in range(64)]
        R = np.array([r[0] for r in rows]); K = np.array([r[1:] for r in rows])
        out[Z] = (T, R, K); i += 65
    return out


sd, wd = read(f"{D}/condtab21sd.dat"), read(f"{D}/condtab21wd.dat")
for Z in (1.0, 2.0, 6.0, 8.0):
    if Z not in sd:
        continue
    T, R, Ks = sd[Z]; _, _, Kw = wd[Z]
    kop_s, kop_w = 10.0 ** (-Ks), 10.0 ** (-Kw)          # opacity up to a common factor T^3/rho
    close = np.abs(kop_s - kop_w) <= 0.1 * kop_s
    sel = (T[None, :] >= 7.0) & (T[None, :] <= 8.4) & (R[:, None] >= 4.0) & (R[:, None] <= 6.5)
    sel = np.broadcast_to(sel, close.shape)
    print(f"Z={Z:4.1f}: whole table {close.mean():5.1%} of points agree within 10%; "
          f"RGB He-core region (lg T 7.0-8.4, lg rho 4.0-6.5) {close[sel].mean():5.1%}")
    if Z == 2.0:
        for r in (4.0, 5.0, 5.5, 6.0):
            j = np.argmin(abs(R - r))
            print("   lg rho %.2f  lg T:" % R[j], " ".join(f"{t:.2f}:{'SUM(x2)' if c else 'mean'}" for t, c in zip(T, close[j]) if 7.0 <= t <= 8.4))
