#!/usr/bin/env python3
"""Pilot of the 4M-star KS on M30_VCBOX99: timing, histogram counting vs exact counting, shift vs exact regeneration.

    pilot.py FITDIR RUN AGE DM EBV [N]      -> prints a report (pilot_<fit>.txt is written by the caller)

Checks
 1. the standard pipeline KS of the cell (n_sim = n_obs, crn seed) = the grid's row (code and setup loaded right);
 2. a widened 4M sCMD at the cell: time, stars in the fit box;
 3. KS from the cumulative histogram vs exact counting on the same sCMD (counting error);
 4. shifted scoring (reference sCMD, observed stars shifted) vs an exact 4M regeneration at the shifted cell, exact
    counting (shift error + independent 4M draw noise), for two shifts.
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scmd4m as B  # noqa: E402

fitdir, run, age, dm, ebv = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
N = int(sys.argv[6]) if len(sys.argv) > 6 else B.N4M
t0 = time.time()
s, ctx = B.load(fitdir)
big = B.Big(ctx)
print(f"context {time.time() - t0:.1f} s; n_obs in KS window {len(big.obs)}; box colour {big.box_c} F606W {big.box_m}; "
      f"exclude {big.excl}; percentile {big.q}", flush=True)

# 1. the standard KS of the cell
_, make = ctx.model(run, age)
t = time.time()
cat = make(np.random.RandomState(s.crn_seed), dm, ebv)
row = ctx.stage3(cat)
print(f"1. standard KS {row['ks_statistic']:.6f} (n_sim {row['n_simulated']}) in {time.time() - t:.1f} s", flush=True)
ref = os.path.join(fitdir.rstrip("/") + "_refined", "combined_2d_ks_results.csv")
if os.path.exists(ref):
    g = pd.read_csv(ref, usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"])
    m = g[(g.simulation_id == run) & ((g.age_gyr - age).abs() < 1e-6) & ((g.distance_modulus - dm).abs() < 5e-4)
          & ((g.extinction_ebv - ebv).abs() < 5e-4)]
    print(f"   grid row(s): {m.ks_statistic.round(6).tolist()}", flush=True)

# 2. a widened big sCMD
n_draw = int(N * big.widen_factor())
t = time.time()
pts = big.draw(run, age, dm, ebv, n=n_draw)
tg = time.time() - t
nb = int(B.in_fit_box(big, pts).sum())
print(f"2. big sCMD: {len(pts)} stars drawn in the widened box, {nb} in the fit box, {tg:.1f} s", flush=True)

# 3. histogram vs exact
t = time.time()
cum = B.Cum(pts)
th = time.time() - t
t = time.time()
ks_h, nbox = B.ks_shifted(big, cum, 0.0, 0.0, return_n=True)
te = time.time() - t
t = time.time()
ks_x, nx = B.ks_exact(big, pts)
tx = time.time() - t
print(f"3. KS histogram {ks_h:.6f} (box count {nbox:.0f}; build {th:.2f} s, eval {1e3 * te:.2f} ms) vs exact {ks_x:.6f} "
      f"(n {nx}, {tx:.1f} s): diff {ks_h - ks_x:+.6f}", flush=True)

# 4. shift vs exact regeneration
for ddm, de in ((0.03, 0.010), (-0.045, -0.012)):
    ks_s = B.ks_shifted(big, cum, ddm, de)
    t = time.time()
    p2 = big.draw(run, age, dm + ddm, ebv + de, n=n_draw)
    ks_r, n2 = B.ks_exact(big, p2)
    p3 = big.draw(run, age, dm + ddm, ebv + de, n=n_draw, seed=s.crn_seed + 1)
    ks_r2, _ = B.ks_exact(big, p3)
    print(f"4. shift ({ddm:+.3f}, {de:+.3f}): shifted {ks_s:.6f}; regenerated exact {ks_r:.6f} (n {n2}), second seed "
          f"{ks_r2:.6f}; shifted - regenerated {ks_s - ks_r:+.6f}; seed-to-seed {ks_r2 - ks_r:+.6f} ({time.time() - t:.0f} s)",
          flush=True)
print(f"total {time.time() - t0:.0f} s")
