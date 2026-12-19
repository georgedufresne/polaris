#!/usr/bin/env python3
"""Quick look of the age-head v8 test: best KS against age per set (scan_v8.py, same scan for all three W variants) next to
the real DSEP4 tracks with the main sequence rebuilt from the tracks (with and without the 0.69 Msun physics-switch
step; ymatch/trackfix) and Ying's isochrones (production fit, Ying's box). Lower = better.
    ks_vs_age_v8.py -> ks_vs_age_v8.png, ks_vs_age_v8.txt"""
import glob, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
YM = f"{HERE}/../ymatch"; INK, MUTED = "#1a1a1a", "#5f5e5a"
RUNS = [int(r) for r in open(f"{HERE}/scan8.runs").read().split()]
sc = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/scan/*.csv")], ignore_index=True)
t = pd.concat([pd.read_csv(f"{YM}/trackfix_{r}.csv") for r in RUNS], ignore_index=True)
y = pd.read_csv(f"{LF}/M30_yingiso_refined/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
y = y[y.simulation_id.isin(RUNS) & y.distance_modulus.between(14.6 - 1e-6, 14.9 + 1e-6)].groupby(["simulation_id", "age_gyr"]).ks_statistic.min()
null = pd.read_csv(f"{LF}/M30_yingiso_refined/bootstrap_2d_ks_results.csv").ks_statistic.values; cut = null.mean() + 3 * null.std()
CUR = [("b7", "W production (interim flow + age head v7)", "#8ab8ee", "-", "o"), ("h8", "W, age head v8 (interim flow)", "#257de0", "-", "o"),
       ("e8", "W ext + age head v8 (new default)", "#0b3f8a", "--", "s")]
fig, axs = plt.subplots(2, 4, figsize=(20, 9), sharex=True, sharey=True)
out = [f"best KS per age; per set: age of the minimum (KS) for each curve; pass line {cut:.4f}"]
for ax, r in zip(axs.flat, RUNS):
    ax.axhline(cut, color=MUTED, lw=0.8, ls="--"); row = []
    for v, lab, col, ls, mk in CUR:
        s = sc[(sc.run == r) & (sc.variant == v)].sort_values("age")
        if len(s):
            ax.plot(s.age, s.ks, color=col, ls=ls, lw=2, marker=mk, ms=3.5, label=lab)
            b = s.loc[s.ks.idxmin()]; row.append(f"{v} {b.age:.1f} ({b.ks:.4f})")
    for v, lab, ls in (("tracks", "DSEP4 real tracks, MS rebuilt from the tracks", "-"), ("noseam", "the same, 0.69 Msun step removed", ":")):
        s = t[(t.run == r) & (t.variant == v)].groupby("age").ks.min()
        ax.plot(s.index, s.values, color=INK, ls=ls, lw=1.6, marker="o", ms=3.5, label=lab); row.append(f"{v} {s.idxmin():.1f} ({s.min():.4f})")
    if r in y.index.get_level_values(0):
        s = y.xs(r, level=0); ax.plot(s.index, s.values, color="#f47230", lw=1.6, label="Ying's isochrones"); row.append(f"Ying {s.idxmin():.1f} ({s.min():.4f})")
    out.append(f"  {r}: " + " | ".join(row))
    ax.set_title(f"set {r}", fontsize=10, color=INK, loc="left"); ax.spines[["top", "right"]].set_visible(False); ax.tick_params(colors=MUTED, labelsize=9)
for ax in axs[1]:
    ax.set_xlabel("Age (Gyr)", color=INK)
for ax in axs[:, 0]:
    ax.set_ylabel("best 2D KS at that age (lower = better)", color=INK)
axs[0, 0].set_ylim(0.008, 0.045); axs[0, 0].set_xlim(10.8, 17.2); axs[0, 0].legend(frameon=False, fontsize=7.5, loc="upper left")
fig.suptitle("M30, age-head v8 test: W with the production age head (v7), with age head v8, and the new W ext + v8, against the real tracks and Ying's isochrones",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.text(0.01, 0.01, "All in Ying's colours. W curves: scan_v8.py (μ 14.56-14.96, E 0-0.06, ages every 0.4). Rebuilt tracks: trackfix (same cells, ages every 1). "
         "Ying: production fit, Ying's box.", fontsize=8, color=MUTED)
fig.subplots_adjust(left=0.05, right=0.99, top=0.9, bottom=0.09, hspace=0.18, wspace=0.06)
fig.savefig(f"{HERE}/ks_vs_age_v8.png", dpi=110, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/ks_vs_age_v8.txt", "w").write(txt + "\n"); print(txt)
