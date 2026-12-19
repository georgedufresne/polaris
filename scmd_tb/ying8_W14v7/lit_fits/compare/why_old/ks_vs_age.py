#!/usr/bin/env python3
"""Why W uses 15-17 Gyr and the other isochrones do not: M30, best KS at each age (best mu, E in the box) per physics set,
for the 8 trackfix sets, from
  W                      production M30_WVC (Ying's colours), Ying's box
  DSEP4, pyeep           production M30_D4F (fine-mass real tracks through pyeep), Ying's box
  DSEP4, rebuilt         the same tracks with the main sequence rebuilt from the tracks (trackfix "tracks"; pyeep misses
                         its own tracks above 14 Gyr), mu 14.56-14.96, E 0-0.06; 12-17 Gyr every 1
  DSEP4, rebuilt, no 0.69 Msun step   trackfix "noseam" (the low-mass physics switch's brightness step removed)
  Ying's isochrones      production M30_yingiso, Ying's box
plus the strict pass line (null mean + 3 sd of the Ying-iso fit). Lower = better.
    ks_vs_age.py -> ks_vs_age.png, ks_vs_age.txt"""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"; YM = f"{LF}/../compare/ymatch"; HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED = "#1a1a1a", "#5f5e5a"
RUNS = [20814, 20273, 20201, 20203, 20228, 20299, 20934, 21125]
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
BOX = ((14.6, 14.9), (0.0, 0.10))


def prod(d):
    x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
    x = x[x.simulation_id.isin(RUNS) & x.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6) & x.extinction_ebv.between(BOX[1][0] - 1e-6, BOX[1][1] + 1e-6)]
    return x.groupby(["simulation_id", "age_gyr"]).ks_statistic.min()


P = {"W (emulator)": (prod(f"{LF}/M30_WVC_refined"), "#257de0", "-", None),
     "DSEP4 real tracks, pyeep isochrones": (prod(f"{LF}/M30_D4F_refined"), "#888780", "-", None),
     "Ying's isochrones": (prod(f"{LF}/M30_yingiso_refined"), "#f47230", "-", None)}
t = pd.concat([pd.read_csv(f"{YM}/trackfix_{r}.csv") for r in RUNS], ignore_index=True)
for v, lab, col, ls in (("tracks", "DSEP4 real tracks, MS rebuilt from the tracks", INK, "-"),
                        ("noseam", "the same, 0.69 Msun physics-switch step removed", INK, ":")):
    P[lab] = (t[t.variant == v].groupby(["run", "age"]).ks.min().rename_axis(["simulation_id", "age_gyr"]), col, ls, "o")
null = pd.read_csv(f"{LF}/M30_yingiso_refined/bootstrap_2d_ks_results.csv").ks_statistic.values
cut = null.mean() + 3 * null.std()
fig, axs = plt.subplots(2, 4, figsize=(20, 9), sharex=True, sharey=True)
out = [f"best KS per age (pass line {cut:.4f}); per set: age of the minimum and KS there"]
for ax, r in zip(axs.flat, RUNS):
    ax.axhline(cut, color=MUTED, lw=0.8, ls="--")
    row = []
    for lab, (s, col, ls, mk) in P.items():
        y = s.xs(r, level=0) if r in s.index.get_level_values(0) else None
        if y is None or y.empty:
            continue
        ax.plot(y.index, y.values, color=col, ls=ls, lw=2, marker=mk, ms=4, label=lab)
        row.append(f"{lab.split(',')[0] if lab.startswith('W') or lab.startswith('Ying') else lab}: {y.idxmin():.1f} ({y.min():.4f})")
    out.append(f"  {r}: " + " | ".join(row))
    ax.set_title(f"set {r}", fontsize=10, color=INK, loc="left")
    ax.spines[["top", "right"]].set_visible(False); ax.tick_params(colors=MUTED, labelsize=9)
for ax in axs[1]:
    ax.set_xlabel("Age (Gyr)", color=INK)
for ax in axs[:, 0]:
    ax.set_ylabel("best 2D KS at that age (lower = better)", color=INK)
axs[0, 0].set_ylim(0.008, 0.045); axs[0, 0].set_xlim(10.8, 17.2)
axs[0, 0].legend(frameon=False, fontsize=8, loc="upper left")
fig.suptitle("M30: fit quality against age, per physics set, for W, the real DSEP4 tracks (as built by pyeep, and rebuilt from the tracks) and Ying's isochrones "
             "(dashed: the 3σ pass line)", fontsize=12, color=INK, x=0.01, ha="left")
fig.text(0.01, 0.01, "All in Ying's colours. W, pyeep and Ying: production fits, Ying's box. Rebuilt tracks (trackfix.py): μ 14.56-14.96, E 0-0.06, ages every 1 Gyr. "
         "Sets: the 4 cut-test sets and 4 more of the fine-mass DSEP4 sets.", fontsize=8, color=MUTED)
fig.subplots_adjust(left=0.05, right=0.99, top=0.9, bottom=0.09, hspace=0.18, wspace=0.06)
fig.savefig(f"{HERE}/ks_vs_age.png", dpi=110, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/ks_vs_age.txt", "w").write(txt + "\n"); print(txt)
