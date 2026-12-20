#!/usr/bin/env python3
"""CONF1DENCE-H test (2026-12-19; emu_h8/README.md): H v1.4 (median of 32 draws per point) vs W ext, same age head v8 and
backbone, Ying's Z, on the fine-mass DSEP4 sets, only the sets every fit kept. Adapted from agehead_v8/compare_v8.py, whose
description follows. Result of the age-head v8 test (M30, Ying's box, the 60 fine-mass DSEP4 sets, Ying's colours): the strict posterior
(lowest-KS cell per (set, age) with KS <= null mean + 3 sd, null-KDE weight; posterior_lit.variant "flat"), each fit with
its own bootstrap null, for
  M30_W8B  production W (interim flow + age head v7)      M30_W8H  interim flow + age head v8
  M30_W8E  W ext + age head v8                            M30_D4F  real DSEP4 tracks (pyeep; unreliable above 14 Gyr)
  M30_yingiso  Ying's isochrones
plus, per set, the best KS near the published age (11.6-13.6) and at old ages (>= 15): how often old wins, pass rates,
and W minus the real tracks on the same set (young and old).
    compare_h8.py -> compare_h8.txt/.png"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
INK, MUTED = "#1a1a1a", "#5f5e5a"
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
SETS = [int(r) for r in open("/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/sets60.runs").read().split()]
# --common: only the sets every fit kept (the driver drops a set whose grid unit crashed; W8E lost 9, W8H 2) -> *_common.*
M = [("W production (age head v7), our Z", "M30_W8B", "#9cc5f0", "-"), ("W, age head v8 only, our Z", "M30_W8H", "#4f93e0", "-"),
     ("W ext + v8, our Z", "M30_W8E", "#0b3f8a", "--"), ("W ext + v8, Ying's Z", "M30_W8S", "#0b3f8a", "-"),
     ("H + v8 (32-draw median), Ying's Z", "M30_H8S", "#1f9e57", "-"), ("DSEP4 real tracks, Ying's Z", "M30_D4F", INK, "-"),
     ("Ying's isochrones", "M30_yingiso", "#f47230", "-")]
COMMON = True   # always: only the sets every fit kept
if COMMON:
    for _f in [f for _, f, _, _ in M if os.path.exists(f"{LF}/{f}_refined/bootstrap_2d_ks_results.csv")]:
        _ids = set(pd.read_csv(f"{LF}/{_f}_refined/combined_2d_ks_results.csv", usecols=["simulation_id"]).simulation_id.unique())
        SETS = [r for r in SETS if r in _ids]
SFX = ""
BOX = ((14.6, 14.9), (0.0, 0.10))
out = [f"M30, Ying's box, {len(SETS)} {'sets kept by every fit' if COMMON else 'shared sets'}; Ying 2025: 12.57 +- 0.54"]
fig, ax = plt.subplots(figsize=(11, 5.6)); T = {}
for lab, f, col, ls in M:
    d = f"{LF}/{f}_refined"
    if not os.path.exists(f"{d}/bootstrap_2d_ks_results.csv"):
        out.append(f"{lab}: not finished"); continue
    x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
    L = {int(k): v for k, v in json.load(open(f"{d}/age_limits.json")).items()}
    x = x[x.simulation_id.isin(SETS) & (x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6)
          & x.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6) & x.extinction_ebv.between(BOX[1][0] - 1e-6, BOX[1][1] + 1e-6)]
    null = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = null.mean(), null.std()
    w = PL.variant(x, PL.Kernel(null), m0, s0, None, mode="flat")
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = float(np.sum(p * w.age_gyr)); sd = float(np.sqrt(np.sum(p * (w.age_gyr - a) ** 2)))
    old = float(np.sum(p[w.age_gyr.values >= 14.5]))
    yg = x[x.age_gyr.between(11.6, 13.6)].groupby("simulation_id").ks_statistic.min(); od = x[x.age_gyr >= 15.0].groupby("simulation_id").ks_statistic.min()
    t = pd.DataFrame({"y": yg, "o": od}); T[f] = t; b = t.dropna()
    bc = x.loc[x.ks_statistic.idxmin()]
    out.append(f"{lab:26s}: posterior {a:.2f} +- {sd:.2f} Gyr ({w.simulation_id.nunique()} sets pass; weight at >= 14.5 Gyr {old:.0%}); null {m0:.4f} +- {s0:.4f} "
               f"({len(null)} draws); best cell {bc.age_gyr:.1f} Gyr KS {bc.ks_statistic:.4f} p {np.mean(null >= bc.ks_statistic):.2f}; "
               f"old beats young in {np.mean(b.o < b.y):.0%} of {len(b)} sets; pass 3 sd young {np.mean(b.y <= m0 + 3 * s0):.0%}, old {np.mean(b.o <= m0 + 3 * s0):.0%}; "
               f"median best KS young {b.y.median():.4f}, old {b.o.median():.4f}")
    h, e = np.histogram(w.age_gyr, bins=np.arange(9.95, 17.16, 0.2), weights=p)
    ax.stairs(h / h.max(), e, color=col, ls=ls, lw=2.3, label=f"{lab}: {a:.1f} ± {sd:.1f} Gyr ({w.simulation_id.nunique()} sets)")
for f in ("M30_W8B", "M30_W8H", "M30_W8E", "M30_W8S", "M30_H8S"):
    if f in T and "M30_D4F" in T:
        j = T[f].join(T["M30_D4F"], lsuffix="_w", rsuffix="_d")
        out.append(f"  {f} minus DSEP4 on the same sets: young median {np.nanmedian(j.y_w - j.y_d):+.4f} ({j[['y_w', 'y_d']].dropna().shape[0]} sets), "
                   f"old median {np.nanmedian(j.o_w - j.o_d):+.4f} (DSEP4 old is pyeep, unreliable)")
ax.axvspan(12.57 - 0.54, 12.57 + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
ax.set_yticks([]); ax.set_ylim(0, 1.45); ax.set_xlabel("Age (Gyr)", color=INK); ax.spines[["top", "right", "left"]].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title(f"M30 age posteriors, same {len(SETS)} physics sets, data, box and pipeline; only the isochrones differ", fontsize=11, color=INK, loc="left")
fig.tight_layout(); fig.savefig(f"{HERE}/compare_h8.png", dpi=120, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/compare_h8.txt", "w").write(txt + "\n"); print(txt)
