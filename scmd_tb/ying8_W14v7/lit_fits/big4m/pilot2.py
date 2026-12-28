#!/usr/bin/env python3
"""Pilot 2: 4M sCMD at a cell, local (mu, E) scan by shifting, then shift vs exact 4M regeneration at cells near the
minimum (KS within 1.5x the local minimum).   pilot2.py FITDIR RUN AGE DM EBV"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scmd4m as B
fitdir, run, age, dm, ebv = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
s, ctx = B.load(fitdir); big = B.Big(ctx)
n_draw = int(B.N4M * big.widen_factor())
t = time.time(); pts = big.draw(run, age, dm, ebv, n=n_draw); cum = B.Cum(pts)
print(f"4M draw + histogram {time.time()-t:.1f} s; in box {int(B.in_fit_box(big, pts).sum())}", flush=True)
ks0x, _ = B.ks_exact(big, pts); print(f"KS at the cell: histogram {B.ks_shifted(big, cum, 0, 0):.6f} exact {ks0x:.6f}", flush=True)
dd = np.round(np.arange(-0.05, 0.0501, 0.005), 4); de = np.round(np.arange(-0.025, 0.02501, 0.0025), 5)
t = time.time()
K = np.array([[B.ks_shifted(big, cum, a, b) if ebv + b >= -1e-9 else np.inf for b in de] for a in dd])
i, j = np.unravel_index(np.argmin(K), K.shape)
print(f"scan {K.size} cells in {time.time()-t:.1f} s; min {K[i,j]:.6f} at dmu {dd[i]:+.3f} dE {de[j]:+.4f}", flush=True)
for a in range(len(dd)):
    print(f"  dmu {dd[a]:+.3f}: " + " ".join(f"{K[a,b]:.4f}" if np.isfinite(K[a,b]) else "  --  " for b in range(len(de))))
cand = [(a, b) for a in range(len(dd)) for b in range(len(de)) if K[a, b] < 1.5 * K[i, j]]
rng = np.random.default_rng(1)
pick = sorted(cand, key=lambda c: -abs(dd[c[0]]) - 2 * abs(de[c[1]]))[:3] + [cand[k] for k in rng.choice(len(cand), 2, replace=False)]
for a, b in pick:
    t = time.time()
    p2 = big.draw(run, age, dm + dd[a], ebv + de[b], n=n_draw); kx, n2 = B.ks_exact(big, p2)
    print(f"  shift ({dd[a]:+.3f}, {de[b]:+.4f}): shifted {K[a,b]:.6f} regenerated exact {kx:.6f} diff {K[a,b]-kx:+.6f} ({time.time()-t:.0f} s)", flush=True)
