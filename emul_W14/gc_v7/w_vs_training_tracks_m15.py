#!/usr/bin/env python3
"""Does W v1.4 reproduce its own training tracks at M15 metallicity? (2026-12-06)
W - DSEP4 for M15 keeps a systematic offset at opalcoef2 = 1 (main sequence 4.4 mmag bluer, SGB-MS span +6.7 mmag;
logs/w_minus_d4_vs_physics.out). This separates emulator error from a code difference: Catherine's training tracks
(DSEE/tracks*, labels run/DSEE_labels.h5) with [Fe/H] -2.45..-2.15 and 0.72-0.86 Msun, against W given the same 22
labels (no conversion: W's own convention). Compared at fixed log L along the track (main sequence log L -0.5, -0.2,
turn-off = hottest point, subgiant at TO log L + 0.3), and the age at the turn-off.
Run with the home conda env: ~/.conda/envs/fidanka-env/bin/python -I w_vs_training_tracks_m15.py"""
import gzip
import os
import sys
import tarfile
import h5py
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_fcfac3c_v7")
from predict_W import WEmulator, AgeHead  # noqa: E402

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
f = h5py.File(f"{C}/run/DSEE_labels.h5", "r")
cols = [c.decode() if isinstance(c, bytes) else c for c in f["columns"][:]]
L = f["data"][:]
ci = {c: k for k, c in enumerate(cols)}
W, ah = WEmulator(), AgeHead()
sel = np.nonzero((L[:, ci["FeH"]] > -2.45) & (L[:, ci["FeH"]] < -2.15) & (L[:, ci["mass"]] > 0.72) & (L[:, ci["mass"]] < 0.86)
                 & np.isin(L[:, ci["Surface Boundary Condition"]], [0, 5]))[0]
rng = np.random.default_rng(3); rng.shuffle(sel)


def track(mc, mass):
    for d in ("tracks_1", "tracks"):
        p = f"{C}/DSEE/{d}/DSEE.mc{mc}.tar"
        if os.path.exists(p):
            with tarfile.open(p) as tf:
                for m in tf.getmembers():
                    if m.name.startswith("iso_m") and m.size > 2000:
                        rows = [l.split() for l in gzip.decompress(tf.extractfile(m).read()).decode().splitlines()
                                if l.strip() and not l.startswith("#") and len(l.split()) == 12]
                        try:
                            return np.array(rows, float)
                        except ValueError:
                            return None
    return None


def at(logL, logT, age, x, ito):
    """log Teff and age at log L = x on the pre-turn-off part (log L increasing)."""
    a = np.interp(x, logL[:ito + 1], logT[:ito + 1]), np.interp(x, logL[:ito + 1], age[:ito + 1])
    return a


out = []
for k in sel:
    if len(out) >= 25:
        break
    mc, mass = int(L[k, ci["mc_num"]]), float(L[k, ci["mass"]])
    t = track(mc, mass)
    if t is None or len(t) < 200 or t[:, 3].max() < 1.5:
        continue
    phys = [float(L[k, ci[n]]) for n in ah.theta]
    eeps = np.arange(202.0, 700.0, 0.5)
    o = W.predict(eeps, np.full(eeps.shape, mass), phys=phys, method="central")
    wage = ah.log_age(eeps, mass, phys)
    wT, wL = o["log_Teff"], o["log_L"]
    tT, tL, tA = t[:, 1], t[:, 3], np.log10(np.maximum(t[:, 0], 1.0))
    # turn-off = hottest point after the ZAMS region (age > 1 Gyr)
    m = tA > 9.0
    itt = np.nonzero(m)[0][np.argmax(tT[m])]
    iw = int(np.argmax(np.where(wage > 9.0, wT, -9)))
    r = [mc, mass, L[k, ci["FeH"]]]
    # main sequence: make log L monotonic up to the turn-off by taking the post-1 Gyr part
    j0t, j0w = np.nonzero(m)[0][0], int(np.nonzero(wage > 9.0)[0][0])
    for x in (-0.5, -0.2):
        Tt = np.interp(x, tL[j0t:itt + 1], tT[j0t:itt + 1]); Tw = np.interp(x, wL[j0w:iw + 1], wT[j0w:iw + 1])
        r.append(Tw - Tt)
    r += [wT[iw] - tT[itt], wL[iw] - tL[itt], wage[iw] - tA[itt]]
    # subgiant: log L = TO + 0.3 on the post-turn-off part
    xs = tL[itt] + 0.3
    post_t = slice(itt, None); post_w = slice(iw, None)
    def first_cross(LL, TT, x):
        idx = np.nonzero(LL >= x)[0]
        if not len(idx) or idx[0] == 0:
            return np.nan
        i = idx[0]; return TT[i - 1] + (x - LL[i - 1]) / (LL[i] - LL[i - 1]) * (TT[i] - TT[i - 1])
    r.append(first_cross(wL[post_w], wT[post_w], xs) - first_cross(tL[post_t], tT[post_t], xs))
    out.append(r)
o = np.array(out)
print(f"{len(o)} training tracks, [Fe/H] {o[:, 2].min():.2f}..{o[:, 2].max():.2f}, mass {o[:, 1].min():.3f}..{o[:, 1].max():.3f}")
names = ["MS dlogTeff @logL-0.5", "MS dlogTeff @logL-0.2", "TO dlogTeff", "TO dlogL", "TO dlog(age)", "SGB dlogTeff @TO+0.3"]
print("W - training track, in mdex: median (16-84%)")
for j, n in enumerate(names):
    x = o[:, 3 + j] * 1e3
    print(f"  {n:24s} {np.nanmedian(x):+7.2f}  ({np.nanpercentile(x, 16):+.2f}..{np.nanpercentile(x, 84):+.2f})")
