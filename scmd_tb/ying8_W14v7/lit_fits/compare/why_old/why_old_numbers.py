#!/usr/bin/env python3
"""Why the old ages win: per physics set, the best KS at the published age (young) and at old ages, for W, DSEP4 real
tracks and Ying's isochrones on the SAME sets, same data and box; plus how the strict posterior's weight (null-KDE
density) turns those KS differences into weight. All in Ying's box, below each fit's age limits.
    why_old_numbers.py -> why_old_numbers.txt, why_old_numbers.png (per set: best KS young vs old, each model)"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
S0 = "/dartfs-hpc/scratch/f007058/scmd_tb"; LF = f"{S0}/ying8_W14v7/lit_fits/fits"; HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED = "#1a1a1a", "#5f5e5a"
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
CASES = {  # cluster: box, published (Ying) age, young window, old threshold, sets file, [(model, dir, limits, null dir)]
    "M30": (((14.6, 14.9), (0.0, 0.10)), 12.57, (11.6, 13.6), 15.0, f"{LF}/M30_D4F.runs_ok",
            [("W (Ying's colours)", f"{LF}/M30_WVC_refined", f"{LF}/M30_WVC_refined/age_limits.json", None),
             ("DSEP4 fine-mass (pyeep)", f"{LF}/M30_D4F_refined", f"{LF}/M30_D4F.age_limits.json", None),
             ("Ying's isochrones", f"{LF}/M30_yingiso_refined", f"{LF}/M30_yingiso_refined/age_limits.json", None)]),
    "M15": (((15.3, 15.6), (0.0, 0.12)), 13.39, (12.4, 14.4), 14.5, f"{S0}/m15_final_mc/runs.txt",
            [("W (MIST)", f"{S0}/m15_final_W14v7_1000_refined", f"{S0}/m15_final_W14v7_1000/m15_age_limits.json", None),
             ("DSEP4 real tracks (MIST)", f"{S0}/m15_final_mc_refined", f"{S0}/m15_final_mc/m15_age_limits_d4mc.json", None),
             ("Ying's isochrones", f"{S0}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json", None)]),
}
out = []
COL = ["#257de0", "#1a1a1a", "#f47230"]
fig, AX = plt.subplots(1, 2, figsize=(14, 6.4))
for ax_i, (cl, (box, ya, (y0, y1), aold, setf, models)) in enumerate(CASES.items()):
    ax = AX[ax_i]
    sets = [int(r) for r in open(setf).read().split()]
    out.append(f"===== {cl}: {len(sets)} shared sets, box mu {box[0]}, E {box[1]}; young = {y0}-{y1} Gyr (published {ya}), old = >= {aold} Gyr")
    T = {}
    for lab, d, lim, nd in models:
        x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
        if lim and os.path.exists(lim):
            L = {int(k): v for k, v in json.load(open(lim)).items()}; x = x[x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6]
        x = x[x.simulation_id.isin(sets) & x.distance_modulus.between(box[0][0] - 1e-6, box[0][1] + 1e-6)
              & x.extinction_ebv.between(box[1][0] - 1e-6, box[1][1] + 1e-6)]
        null = pd.read_csv(f"{nd or d}/bootstrap_2d_ks_results.csv").ks_statistic.values
        m0, s0 = null.mean(), null.std(); K = PL.Kernel(null)
        yg = x[x.age_gyr.between(y0, y1)].groupby("simulation_id").ks_statistic.min()
        od = x[x.age_gyr >= aold].groupby("simulation_id").ks_statistic.min()
        t = pd.DataFrame({"young": yg, "old": od}); T[lab] = t
        both = t.dropna()
        dz = (both.young - both.old) / s0
        wy, wo = K(both.young.values, 0.0), K(both.old.values, 0.0)
        out.append(f"--- {lab}: null mean {m0:.4f}, sd {s0:.4f}, strict cut {m0 + 3 * s0:.4f}; max age {x.age_gyr.max():.1f}")
        out.append(f"    sets with both ages scored: {len(both)}; old beats young in {np.mean(both.old < both.young):.0%}")
        out.append(f"    best KS young: median {both.young.median():.4f} (z {np.median((both.young - m0) / s0):+.2f}); "
                   f"old: median {both.old.median():.4f} (z {np.median((both.old - m0) / s0):+.2f})")
        out.append(f"    young - old, in null sd: median {np.median(dz):+.2f} (16-84 %: {np.percentile(dz, 16):+.2f} .. {np.percentile(dz, 84):+.2f})")
        out.append(f"    pass strict cut: young {np.mean(both.young <= m0 + 3 * s0):.0%}, old {np.mean(both.old <= m0 + 3 * s0):.0%}")
        ci = [l for l, *_ in models].index(lab)
        ax.scatter(both.young, both.old, s=10 if len(both) > 100 else 22, color=COL[ci], alpha=0.55, lw=0,
                   label=f"{lab}: old beats young in {np.mean(both.old < both.young):.0%} of {len(both)} sets")
        if ci == 0:
            ax.axvline(m0 + 3 * s0, color=MUTED, lw=0.8, ls=":"); ax.axhline(m0 + 3 * s0, color=MUTED, lw=0.8, ls=":")
        out.append(f"    total null-KDE weight (strict rule, young vs old cells): young {wy[both.young <= m0 + 3*s0].sum():.1f}, old {wo[both.old <= m0 + 3*s0].sum():.1f}")
    # same set, same age window: W vs the others
    labs = list(T)
    for a in labs[1:]:
        j = T[labs[0]].join(T[a], lsuffix="_W", rsuffix="_o").dropna()
        if len(j):
            out.append(f"  same sets ({len(j)}): KS {labs[0]} minus {a}: young median {np.median(j.young_W - j.young_o):+.4f}, old median {np.median(j.old_W - j.old_o):+.4f}")
    lo_, hi_ = 0.006, 0.05
    ax.plot([lo_, hi_], [lo_, hi_], color=MUTED, lw=0.8); ax.set_xlim(lo_, hi_); ax.set_ylim(lo_, hi_)
    ax.text(hi_ * 0.97, lo_ * 1.3, "below the line: the old age fits better", ha="right", fontsize=8, color=MUTED)
    ax.set_xlabel(f"best KS near the published age ({y0}-{y1} Gyr)", color=INK); ax.set_ylabel(f"best KS at old ages (>= {aold} Gyr)", color=INK)
    ax.set_title(f"{cl}: each point is one physics set (dotted: the 3σ pass cut)", fontsize=10, color=INK, loc="left")
    ax.spines[["top", "right"]].set_visible(False); ax.legend(frameon=False, fontsize=8, loc="upper left")
    # how the weight amplifies: density ratio vs KS offset
    null = pd.read_csv(f"{models[-1][1]}/bootstrap_2d_ks_results.csv").ks_statistic.values; K = PL.Kernel(null); m0, s0 = null.mean(), null.std()
    out.append("  null-KDE weight relative to a KS at the null mean, for KS = mean + k sd: " +
               ", ".join(f"k={k:+.0f}: {K(np.array([m0 + k * s0]), 0.0)[0] / K(np.array([m0]), 0.0)[0]:.2f}" for k in (-2, -1, 0, 1, 2, 3)))
fig.suptitle("Same physics sets, same data and box: does the old age or the published age fit better? W vs real tracks vs Ying's isochrones",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.text(0.01, 0.01, "M30: all in Ying's colours, DSEP4 = fine-mass real tracks (pyeep isochrones, unreliable above 14 Gyr). "
         "M15: W and DSEP4 in MIST colours (DSEP4 stops at 15 Gyr), Ying in his.", fontsize=8, color=MUTED)
fig.subplots_adjust(left=0.06, right=0.99, top=0.88, bottom=0.12, wspace=0.18)
fig.savefig(f"{HERE}/why_old_numbers.png", dpi=120, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/why_old_numbers.txt", "w").write(txt + "\n"); print(txt)
