#!/usr/bin/env python3
"""Age posteriors only: real DSEP4 tracks vs Ying's isochrones vs W, same physics sets, same pipeline and rule (strict:
lowest-KS cell per (set, age) with KS <= null mean + 3 sd, weighted by the null's KDE density).
  M15: the 500 DSEP4 Monte Carlo sets; box mu 15.30-15.60, E 0-0.12; ages <= 15 (the DSEP4 grid top); W and DSEP4 in MIST
       colours, Ying's isochrones in his.
  M30: the 60 fine-mass DSEP4 sets (M30_D4F, Monte Carlo on, his Z); Ying's box; W in Ying's colours (M30_WVC), DSEP4 in
       Ying's colours; ages <= 16. DSEP4's own bootstrap null if it exists, else the Ying-iso fit's (same data and stars).
       The DSEP4 (pyeep) isochrones are unreliable above 14 Gyr (WHY.md item 11).
    posteriors3.py -> posteriors3.png, posteriors3.txt"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
S0 = "/dartfs-hpc/scratch/f007058/scmd_tb"; LF = f"{S0}/ying8_W14v7/lit_fits/fits"; HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED = "#1a1a1a", "#5f5e5a"; C = {"DSEP4 real tracks": "#1a1a1a", "Ying's isochrones": "#f47230", "W emulator": "#257de0"}
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]


def rows_of(d):
    p = f"{d}/combined_2d_ks_results.csv"
    if os.path.exists(p):
        return pd.read_csv(p, usecols=COLS)
    return pd.concat([pd.read_csv(f, usecols=COLS) for f in glob.glob(f"{d}/units/*/*.ks.csv")])


def post(d, sets, box, amax, lim=None, null_dir=None):
    x = rows_of(d)
    if lim and os.path.exists(lim):
        L = {int(k): v for k, v in json.load(open(lim)).items()}; x = x[x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6]
    x = x[x.simulation_id.isin(sets) & x.distance_modulus.between(box[0][0] - 1e-6, box[0][1] + 1e-6)
          & x.extinction_ebv.between(box[1][0] - 1e-6, box[1][1] + 1e-6) & (x.age_gyr <= amax + 1e-6)]
    nd = d if os.path.exists(f"{d}/bootstrap_2d_ks_results.csv") else null_dir
    null = pd.read_csv(f"{nd}/bootstrap_2d_ks_results.csv").ks_statistic.values
    w = PL.variant(x, PL.Kernel(null), null.mean(), null.std(), None, mode="flat")
    return w, nd != d


CASES = {
    "M15": (((15.30, 15.60), (0.0, 0.12)), 15.0, [int(r) for r in open(f"{S0}/m15_final_mc/runs.txt").read().split()], 13.39, 0.39,
            [("DSEP4 real tracks", f"{S0}/m15_final_mc_refined", f"{S0}/m15_final_mc/m15_age_limits_d4mc.json"),
             ("Ying's isochrones", f"{S0}/m15_final_yingiso_refined", None),
             ("W emulator", f"{S0}/m15_final_W14v7_1000_refined", f"{S0}/m15_final_W14v7_1000/m15_age_limits.json")]),
    "M30": (((14.6, 14.9), (0.0, 0.10)), 16.0, [int(r) for r in open(f"{LF}/M30_D4F.runs_ok").read().split()], 12.57, 0.54,
            [("DSEP4 real tracks", f"{LF}/M30_D4F_refined" if os.path.exists(f"{LF}/M30_D4F_refined/combined_2d_ks_results.csv") else f"{LF}/M30_D4F", f"{LF}/M30_D4F.age_limits.json"),
             ("Ying's isochrones", f"{LF}/M30_yingiso_refined", f"{LF}/M30_yingiso_refined/age_limits.json"),
             ("W emulator", f"{LF}/M30_WVC_refined", f"{LF}/M30_WVC_refined/age_limits.json")]),
}
fig, axs = plt.subplots(1, 2, figsize=(15, 5.2))
out = []
for ax, (cl, (box, amax, sets, ya, ys, models)) in zip(axs, CASES.items()):
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=10)
    ax.axvspan(ya - ys, ya + ys, color="#e6e5e1", lw=0, zorder=0, label=f"Ying et al. 2025: {ya:.1f} ± {ys:.1f} Gyr")
    bins = np.arange(9.95, amax + 0.16, 0.2)
    for lab, d, lim in models:
        w, borrowed = post(d, sets, box, amax, lim, null_dir=models[1][1])
        p = w.P_KS_normalized.values; a = np.sum(p * w.age_gyr); sd = np.sqrt(np.sum(p * (w.age_gyr - a) ** 2))
        y, e = np.histogram(w.age_gyr, bins=bins, weights=p)
        ax.stairs(y / y.max(), e, color=C[lab], lw=2.4, label=f"{lab}: {a:.1f} ± {sd:.1f} Gyr")
        out.append(f"{cl} {lab:18s}: {a:.2f} +- {sd:.2f} Gyr, {w.simulation_id.nunique()} sets carry weight{' (null borrowed from the Ying-iso fit)' if borrowed else ''}")
    ax.set_yticks([]); ax.set_ylim(0, 1.42); ax.set_xlabel("Age (Gyr)", color=INK); ax.set_xlim(9.8, amax + 0.3)
    ax.set_title(f"{cl}: same {len(sets)} physics sets, same data and pipeline", fontsize=11, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
fig.suptitle("Age posteriors: real DSEP4 tracks vs Ying's isochrones vs the W emulator", fontsize=13, color=INK, x=0.01, ha="left")
fig.text(0.01, 0.01, "M15: W and DSEP4 in MIST colours, Ying's isochrones in his. M30: all in Ying's colours; DSEP4 (fine-mass tracks) isochrones are unreliable above 14 Gyr.",
         fontsize=8, color=MUTED)
fig.subplots_adjust(left=0.03, right=0.99, top=0.85, bottom=0.14, wspace=0.12)
fig.savefig(f"{HERE}/posteriors3.png", dpi=130, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/posteriors3.txt", "w").write(txt + "\n"); print(txt)
