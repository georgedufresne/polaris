#!/usr/bin/env python3
"""Per-cluster summary of the W ext + age head v8 refits (2026-12-19), from lit_fits/results.csv (collect_results.py):
for every cluster, the literature-prior age (primary number; mean +- sd, runs used / total) and the strict grid
posterior of W v1.4 (production, age head v7), W ext + v8 (*_W8), DSEP4 (Monte Carlo on) and Ying's isochrones in our
pipeline, next to Ying et al. 2025 Table 7.
    compare_w8.py        -> compare_w8.txt (stdout) and compare_w8.png"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
G = os.path.dirname(os.path.abspath(__file__))
YING = {"M15": (13.39, 0.39), "M30": (12.57, 0.54), "M55": (12.22, 0.56), "NGC4147": (12.48, 0.54),
        "NGC5053": (13.14, 0.54), "NGC5466": (11.82, 0.73), "NGC6362": (11.61, 0.98), "47Tuc": (11.76, 0.76)}
CL = [("M30", "M30_W", "M30_W8", "M30_D4", "M30_yingiso"), ("M15", "M15_W", "M15_W8", "M15_DSEP4", "M15_yingiso"),
      ("M55", "M55A_W", "M55A_W8", "M55A_D4", "M55_yingiso"), ("NGC4147", "NGC4147_W", "NGC4147_W8", "NGC4147_D4", "NGC4147_yingiso"),
      ("NGC5053", "NGC5053_W", "NGC5053_W8", None, "NGC5053_yingiso"), ("NGC5466", "NGC5466_W", "NGC5466_W8", "NGC5466_D4", "NGC5466_yingiso"),
      ("NGC6362", "NGC6362_W", "NGC6362_W8", None, None), ("47Tuc", "47Tuc_W", "47Tuc_W8", "47Tuc_DSEP4", None)]
r = pd.read_csv(f"{L}/results.csv").set_index("fit")


def get(fit, col):
    if fit is None or fit not in r.index or pd.isna(r.loc[fit, f"{col}_age"]):
        return None
    x = r.loc[fit]
    runs = f"{x.prior_runs:.0f}/{x.prior_runs_total:.0f}" if col == "prior" and not pd.isna(x.prior_runs) else ""
    return float(x[f"{col}_age"]), float(x[f"{col}_sd"]), runs


def fmt(v):
    return "—" if v is None else f"{v[0]:5.2f} ± {v[1]:.2f}" + (f" ({v[2]})" if v[2] else "")


out = ["W ext + age head v8 refits: literature-prior age (Gyr; runs used/total), then the strict grid posterior",
       f"{'cluster':8s} | {'Ying 2025':12s} | {'W v1.4 (v7 head)':24s} | {'W ext + v8':24s} | {'DSEP4 MC on':24s} | {'Ying iso, our pipeline':24s}"]
rows = []
for cl, w7, w8, d4, yi in CL:
    v = {k: get(f, "prior") for k, f in (("w7", w7), ("w8", w8), ("d4", d4), ("yi", yi))}
    s = {k: get(f, "grid_strict") for k, f in (("w7", w7), ("w8", w8), ("d4", d4), ("yi", yi))}
    out.append(f"{cl:8s} | {YING[cl][0]:5.2f} ± {YING[cl][1]:.2f} | {fmt(v['w7']):24s} | {fmt(v['w8']):24s} | {fmt(v['d4']):24s} | {fmt(v['yi']):24s}")
    out.append(f"{'  strict':8s} | {'':12s} | {fmt(s['w7']):24s} | {fmt(s['w8']):24s} | {fmt(s['d4']):24s} | {fmt(s['yi']):24s}")
    rows.append((cl, v))
print("\n".join(out))
open(f"{G}/compare_w8.txt", "w").write("\n".join(out) + "\n")
fig, ax = plt.subplots(figsize=(10, 5.2))
style = [("w7", "W v1.4 (age head v7)", "#8ab8ee", "o", -0.24), ("w8", "W ext + age head v8", "#0b3f8a", "s", -0.08),
         ("d4", "DSEP4, Monte Carlo on", "#1a1a1a", "D", 0.08), ("yi", "Ying's isochrones, our pipeline", "#f47230", "^", 0.24)]
for k, lab, col, mk, dx in style:
    pts = [(i + dx, v[k][0], v[k][1]) for i, (cl, v) in enumerate(rows) if v[k] is not None]
    if pts:
        x, y, e = map(np.array, zip(*pts))
        ax.errorbar(x, y, yerr=e, fmt=mk, color=col, ms=7, lw=1.6, capsize=0, label=lab)
for i, (cl, _) in enumerate(rows):
    ax.add_patch(plt.Rectangle((i - 0.38, YING[cl][0] - YING[cl][1]), 0.76, 2 * YING[cl][1], color="#e6e5e1", lw=0, zorder=0))
    ax.plot([i - 0.38, i + 0.38], [YING[cl][0]] * 2, color="#5f5e5a", lw=1, zorder=0)
ax.plot([], [], color="#5f5e5a", lw=1, label="Ying et al. 2025 (± sd band)")
ax.set_xticks(range(len(rows))); ax.set_xticklabels([c for c, _ in rows])
ax.set_ylabel("Age (Gyr), literature prior"); ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper right")
ax.set_title("Cluster ages: W v1.4 (age head v7) vs W ext + age head v8, against DSEP4 and Ying", loc="left", fontsize=11)
fig.tight_layout(); fig.savefig(f"{G}/compare_w8.png", dpi=120, facecolor="white")
