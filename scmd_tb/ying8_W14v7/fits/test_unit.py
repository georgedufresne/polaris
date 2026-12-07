#!/usr/bin/env python3
"""One (run, age) of a cluster's grid, outside the worker: context build time, observed fit stars after the ridge cut
(vs Ying's fit-star file), time per age, the best cells, and a plot of the observed stars with the best sCMD.
    test_unit.py CLUSTER RUN AGE"""
import json
import os
import sys
import time

H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np                                                         # noqa: E402
import pandas as pd                                                        # noqa: E402
from isochronetoolbox.scmd import Setup, context, regenerate               # noqa: E402
from isochronetoolbox.scmd.pipeline import process_age, _window           # noqa: E402

cl, run, age = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
SD = cl if "/" in cl else f"{H}/{cl}"          # a cluster here, or any fit directory (e.g. the M15 W fit, for reference)
OUTPNG = f"{H}/{cl}" if "/" not in cl else H
S = Setup(**{k: v for k, v in json.load(open(f"{SD}/setup.json")).items() if k in Setup.__dataclass_fields__})
cl = S.name if "/" in cl else cl
t0 = time.time()
ctx = context(S)
t1 = time.time()
print(f"{cl}: context {t1 - t0:.0f} s; fit stars (ridge cut, window {S.sgb_v - 2:.2f}-{S.sgb_v + 2:.2f}): {ctx.n_target}; "
      f"in KS window {len(ctx.obs3)}; trace-box stars {ctx.rcut.n_trace}; cells {len(S.dm) * len(S.ebv)}", flush=True)
yf = S.obs if "ying_" in S.obs else None
if yf:
    y = pd.read_csv(yf)
    print(f"  Ying's fit stars: {len(y)} (her 0.08-mag fiducial cut; ours: ridge width {S.ridge_width})")
js, ks = process_age(ctx, run, age)
t2 = time.time()
k = pd.DataFrame(ks).sort_values("ks_statistic")
print(f"  run {run} {age} Gyr: {len(js)} cells scored, {len(k)} to stage 3, {t2 - t1:.0f} s per age "
      f"(-> {(t2 - t1) * len(S.ages) * 1000 / 3600:.0f} CPU-h for 1000 runs x {len(S.ages)} ages)")
print(k[["distance_modulus", "extinction_ebv", "ks_statistic", "kde_js", "n_observed", "n_simulated"]].head(5).to_string(index=False))
b = k.iloc[0]
cat = regenerate(ctx, run, age, b.distance_modulus, b.extinction_ebv)
p = ctx.points(cat)
import matplotlib                                                          # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                            # noqa: E402
fig, ax = plt.subplots(1, 3, figsize=(15, 7), sharex=True, sharey=True)
ax[0].scatter(ctx.obs[:, 0], ctx.obs[:, 1], s=0.3, c="k", alpha=0.4, linewidths=0, rasterized=True)
ax[0].plot(ctx.rcut.ridge.color, ctx.rcut.ridge.mag, "r-", lw=0.8)
ax[0].set_title(f"{cl} our fit stars: {len(ctx.obs)}")
if yf:
    ax[1].scatter(y.vi, y.v, s=0.3, c="b", alpha=0.4, linewidths=0, rasterized=True)
    ax[1].set_title(f"Ying's fit stars: {len(y)}")
ax[2].scatter(p[:, 0], p[:, 1], s=0.3, c="C3", alpha=0.4, linewidths=0, rasterized=True)
ax[2].set_title(f"run {run} {age} Gyr mu {b.distance_modulus:.2f} E {b.extinction_ebv:.2f} KS {b.ks_statistic:.4f}")
for a in ax:
    a.set_xlim(*S.ks_window[0]); a.set_ylim(S.sgb_v + 2.1, S.sgb_v - 2.1)
    a.set_xlabel("F606W - F814W")
ax[0].set_ylabel("F606W")
fig.tight_layout()
fig.savefig(f"{OUTPNG}/test_unit_{cl}_{run}_{age}.png", dpi=110)


def ms_width(pts, ridge, lo, hi):
    """Robust sigma (1.4826 MAD) of the colour offset from the ridge, F606W in (lo, hi)."""
    m = (pts[:, 1] > lo) & (pts[:, 1] < hi)
    o = np.argsort(ridge.mag)
    d = pts[m, 0] - np.interp(pts[m, 1], ridge.mag[o], ridge.color[o])
    return 1.4826 * np.median(np.abs(d - np.median(d))), int(m.sum())


lo, hi = S.sgb_v + 0.6, S.sgb_v + 1.9
wo, no = ms_width(ctx.obs, ctx.rcut.ridge, lo, hi)
sr = ctx.rcut.trace(p[:, 0], p[:, 1])
ws, ns = ms_width(p, sr, lo, hi)
print(f"  MS colour width (F606W {lo:.2f}-{hi:.2f}): observed {wo:.4f} ({no} stars), best sCMD {ws:.4f} ({ns}); "
      f"extra sigma needed in colour ~{np.sqrt(max(wo ** 2 - ws ** 2, 0)):.4f}")
