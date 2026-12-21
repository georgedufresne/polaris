#!/usr/bin/env python3
"""M30_W8S on its own (2026-12-21; user: "show what the posterior looked like for this: M30_W8S"): W ext + age head v8 at
Ying's Z on the fine-mass DSEP4 sets (Ying's box, M30_WVC setup), its strict posterior next to the real DSEP4 tracks
(same sets and Z), H (same masses) and Ying's isochrones, on the sets all four kept; plus where its weight sits per set.
    w8s_posterior.py -> w8s_posterior.png"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
INK, MUTED = "#1a1a1a", "#5f5e5a"
M = [("W ext + v8, Ying's Z (M30_W8S)", "M30_W8S", "#5b2a86", 3.0), ("DSEP4 real tracks, Ying's Z", "M30_D4F", INK, 1.8),
     ("H + v8, Ying's Z", "M30_H8S", "#1f9e57", 1.8), ("Ying's isochrones", "M30_yingiso", "#f47230", 1.8)]
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
BOX = ((14.6, 14.9), (0.0, 0.10))
sets = set(int(r) for r in open("/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/sets60.runs").read().split())
X = {}
for lab, f, col, lw in M:
    d = f"{LF}/{f}_refined"; x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
    L = {int(k): v for k, v in json.load(open(f"{d}/age_limits.json")).items()}
    X[f] = x[(x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6) & x.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6)
             & x.extinction_ebv.between(BOX[1][0] - 1e-6, BOX[1][1] + 1e-6)]
    sets &= set(X[f].simulation_id.unique())
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(16, 5.8), gridspec_kw=dict(width_ratios=[1.35, 1]))
for lab, f, col, lw in M:
    x = X[f][X[f].simulation_id.isin(sets)]
    null = pd.read_csv(f"{LF}/{f}_refined/bootstrap_2d_ks_results.csv").ks_statistic.values
    w = PL.variant(x, PL.Kernel(null), null.mean(), null.std(), None, mode="flat")
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = float(np.sum(p * w.age_gyr)); sd = float(np.sqrt(np.sum(p * (w.age_gyr - a) ** 2)))
    h, e = np.histogram(w.age_gyr, bins=np.arange(9.95, 17.16, 0.2), weights=p)
    ax.stairs(h / h.max(), e, color=col, lw=lw, label=f"{lab}: {a:.2f} ± {sd:.2f} Gyr ({w.simulation_id.nunique()} sets pass, "
              f"≥ 14.5 Gyr {np.sum(p[w.age_gyr.values >= 14.5]):.0%})")
    if f == "M30_W8S":
        ps = pd.Series(p, index=w.simulation_id.values).groupby(level=0).sum().sort_values(ascending=False)
        am = pd.DataFrame({"s": w.simulation_id.values, "a": w.age_gyr.values, "p": p}).groupby("s").apply(lambda g: np.sum(g.p * g.a) / g.p.sum())
        ax2.scatter(am[ps.index], ps.values * 100, s=30, color=col, alpha=0.85)
        for s_ in ps.index[:5]:
            ax2.annotate(str(int(s_)), (am[s_], ps[s_] * 100), fontsize=8, color=MUTED, xytext=(4, 2), textcoords="offset points")
        print(f"M30_W8S: {a:.2f} +- {sd:.2f} Gyr; top sets by weight: " + ", ".join(f"{int(k)} {v:.1%} at {am[k]:.1f} Gyr" for k, v in ps.head(6).items()))
ax.axvspan(12.57 - 0.54, 12.57 + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
ax.set_yticks([]); ax.set_ylim(0, 1.45); ax.set_xlabel("Age (Gyr)", color=INK); ax.spines[["top", "right", "left"]].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc="upper right")
ax.set_title(f"M30 strict posterior, {len(sets)} physics sets kept by all four, Ying's box, 95th-percentile KS", fontsize=10.5, color=INK, loc="left")
ax2.set_xlabel("weighted mean age of the set (Gyr)", color=INK); ax2.set_ylabel("share of M30_W8S's posterior weight (%)", color=INK)
ax2.axvspan(12.57 - 0.54, 12.57 + 0.54, color="#e6e5e1", lw=0, zorder=0); ax2.spines[["top", "right"]].set_visible(False)
ax2.set_title("M30_W8S: which physics sets carry the weight, and at what age", fontsize=10.5, color=INK, loc="left")
fig.tight_layout(); fig.savefig(f"{HERE}/w8s_posterior.png", dpi=120, facecolor="white")
