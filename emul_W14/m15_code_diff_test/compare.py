#!/usr/bin/env python3
"""m15_code_diff_test: does switching DSEP4's OPAL Monte Carlo scaling off make DSEP4 match W (= Catherine's code, which
W reproduces to ~1 mmag at M15 metallicity)? Tracks at fixed mass, compared at fixed log L before the turn-off, at the
turn-off (hottest point after 1 Gyr) and on the subgiant branch (turn-off log L + 0.3). W gets the same var file with the
production mapping (../gc_v7/gen_gc_iso.phys_for, cond 0) and the [Fe/H] conversion (DSEP4 used our gs98getz).
1 mdex in log Teff is about 4 mmag in F606W-F814W here. Run with the home conda env (torch)."""
import gzip
import os
import sys
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_fcfac3c_v7")
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7")
from predict_W import WEmulator, AgeHead  # noqa: E402
import gen_gc_iso as G                    # noqa: E402

X = "/dartfs-hpc/scratch/f007058/emul_W14/m15_code_diff_test"
W, ah = WEmulator(), AgeHead()
lh, default = W.fmt["label_header"], W.fmt["label_default"]
G.PREFIX = "var."


def dsep(base, s, m):
    p = f"{X}/{base}/{s}/iso_m{m:04d}.fehT.{s}.gz"
    if not os.path.exists(p):
        return None
    rows = [l.split() for l in gzip.open(p, "rt") if l.strip() and not l.lstrip().startswith("#")]
    a = np.array([r for r in rows if len(r) == 12], float)
    return a[:, 3], a[:, 1], np.log10(np.maximum(a[:, 0], 1.0))       # log L, log Teff, log age


def wtrack(s, m):
    phys = G.phys_for(s, f"{X}/var", lh, default, "zero")
    feh, afe = phys[0], phys[2]
    phys[lh.index("FeH")] = G.feh_for_z(G.getz(feh, afe) / 1.121, afe)
    p22 = list(np.asarray(phys[:22], float))
    e = np.arange(202.0, 720.0, 0.25)
    o = W.predict(e, np.full(e.shape, m / 1000), phys=p22, method="central")
    return o["log_L"], o["log_Teff"], ah.log_age(e, m / 1000, p22)


def feats(t, mass):
    L, T, A = t
    ok = A > 9.0
    i0 = int(np.nonzero(ok)[0][0]); ito = i0 + int(np.argmax(T[i0:]))
    pre = slice(i0, ito + 1)
    xs = (-0.6, -0.4) if mass < 700 else (-0.2, 0.0)
    out = [np.interp(x, L[pre], T[pre]) for x in xs]
    out += [T[ito], L[ito], A[ito]]
    post_L, post_T = L[ito:], T[ito:]
    j = np.nonzero(post_L >= L[ito] + 0.3)[0]
    out.append(np.interp(L[ito] + 0.3, post_L[j[0] - 1:j[0] + 1], post_T[j[0] - 1:j[0] + 1]) if len(j) and j[0] > 0 else np.nan)
    return np.array(out)


print(f"{'set':6s} {'mass':5s} {'case':18s} {'MS1 dT':>8s} {'MS2 dT':>8s} {'TO dT':>8s} {'TO dL':>8s} {'TO dlogA':>9s} {'SGB dT':>8s}   (mdex)")
for s in open(f"{X}/sets.txt").read().split():
    op2 = float(open(f"{X}/var/var.{s}").read().split("\n")[17].split()[0])
    for m in (650, 750, 800):
        a, b = dsep("tracks_opal", s, m), dsep("tracks_noopal", s, m)
        w = feats(wtrack(s, m), m)
        for lab, t in (("W - DSEP4(opal on)", a), ("W - DSEP4(opal off)", b)):
            if t is None:
                print(f"{s:6s} {m:5d} {lab:18s} missing"); continue
            d = (w - feats(t, m)) * 1e3
            print(f"{s:6s} {m:5d} {lab:18s} " + " ".join(f"{x:+8.2f}" for x in d[:4]) + f" {d[4]:+9.2f} {d[5]:+8.2f}   opalcoef2 {op2:.3f}")
