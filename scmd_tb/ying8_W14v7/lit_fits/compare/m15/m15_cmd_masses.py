#!/usr/bin/env python3
"""M15, one physics set: the isochrones themselves with stellar masses marked, so a slide along the sequence is visible.
W, real DSEP4 tracks (pyeep) and Ying's tracks + his iso code, all in MIST colours from L/Teff/g, at 13 and 14 Gyr.
Columns: the whole sequence; the turnoff; the subgiant branch and lower giant branch. Stars mark the same masses on each
model (DSEP4 turnoff mass - 0.08 ... - 0.01 every 0.01, the turnoff, then + 0.002, 0.004, 0.006 after it), labelled on
DSEP4. Sets: argv (default the set with the largest weight in the W posterior and one of the two sets where both pass).
    m15_cmd_masses.py [RUN ...] -> m15_cmd_masses_<RUN>.png"""
import os, sys
import matplotlib
import numpy as np
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
S = "/dartfs-hpc/scratch/f007058/scmd_tb"; L = f"{S}/ying8_W14v7/lit_fits"
sys.path.insert(0, f"{L}/hypo/code"); sys.path.insert(0, f"{S}/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, theo_blocks                   # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); INK, MUTED = "#1a1a1a", "#5f5e5a"
C = {"DSEP4": "#1a1a1a", "W": "#257de0", "Ying": "#f47230"}
NAME = {"DSEP4": "DSEP4 real tracks (our code)", "W": "W emulator", "Ying": "Ying's tracks + his iso code"}
bc = BCTable(f"{S}/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")


def load(run, age):
    o = {}
    o["W"] = mags(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m15w1000/{run}/isos/isochrones_example.txt", age), bc)
    t, rows = select_age(read_isochrones(f"/dartfs-hpc/scratch/f007058/M15/iso_dsep4mc/{run}/isos/isochrones_example.txt"), age, True)
    o["DSEP4"] = mags(rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy(), bc)
    b = theo_blocks(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{run}").get(round(age * 1000))
    if b is not None:
        o["Ying"] = mags(b[:, :4], bc)
    res = {}
    for k, (m, v, c) in o.items():
        m, v, c = (np.asarray(x) for x in (m, v, c)); s = np.argsort(m); m, v, c = m[s], v[s], c[s]
        tip = int(np.argmin(v)); res[k] = (m[:tip + 1], v[:tip + 1], c[:tip + 1])
    return res


def at_mass(iso, M):                       # what the sCMD code does: linear in mass between isochrone points
    m, v, c = iso
    return np.interp(M, m, c), np.interp(M, m, v)


runs = [int(x) for x in sys.argv[1:]] or [10045, 10001]
for run in runs:
    fig, axs = plt.subplots(2, 3, figsize=(19, 12.5), gridspec_kw=dict(width_ratios=[1.0, 1.15, 1.15]))
    for row, age in enumerate((13.0, 14.0)):
        try:
            I = load(run, age)
        except Exception as ex:                                     # noqa: BLE001
            print(run, age, "skip", repr(ex)[:80]); continue
        m, v, c = I["DSEP4"]; ito = int(np.argmin(np.where(m < 1.2, c, 9))); mto = m[ito]
        marks = [round(mto - d, 3) for d in (0.08, 0.06, 0.04, 0.03, 0.02, 0.01)] + [mto] + [mto + d for d in (0.002, 0.004, 0.006)]
        cto, vto = c[ito], v[ito]
        views = [(axs[row, 0], (0.38, 1.02), (7.0, -1.0), "whole sequence"),
                 (axs[row, 1], (cto - 0.035, cto + 0.06), (vto + 1.3, vto - 0.9), "turnoff"),
                 (axs[row, 2], (cto - 0.01, cto + 0.30), (vto - 0.4, vto - 2.6), "subgiant and lower giant branch")]
        for ax, xl, yl, ttl in views:
            ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
            for k in ("DSEP4", "Ying", "W"):
                if k not in I:
                    continue
                mm, vv, cc = I[k]
                ax.plot(cc, vv, color=C[k], lw=2.4 if k == "DSEP4" else 1.6, ls="--" if k == "Ying" else "-", label=NAME[k], zorder=2)
                for M in marks:
                    if M <= mm[-1]:
                        x, y = at_mass(I[k], M)
                        ax.plot(x, y, marker="*", ms=12 if ax is not axs[row, 0] else 8, color=C[k], mec="white", mew=0.6, zorder=3)
                        if k == "DSEP4" and xl[0] < x < xl[1] and yl[1] < y < yl[0] and ax is not axs[row, 0]:
                            ax.annotate(f"{M:.3f}", (x, y), xytext=(6, -3), textcoords="offset points", fontsize=8, color=MUTED)
            ax.set_xlim(*xl); ax.set_ylim(*yl)
            ax.set_xlabel("F606W − F814W (MIST)", color=INK); ax.set_ylabel("M606", color=INK)
            ax.set_title(f"{age:.0f} Gyr, {ttl}", fontsize=10, color=INK, loc="left")
        axs[row, 0].legend(frameon=False, fontsize=9, loc="lower left")
    fig.suptitle(f"M15 set {run}: the same physics three ways (MIST colours). Stars = the same stellar masses on each model "
                 f"(labels on the real DSEP4 track)", fontsize=12, color=INK, x=0.01, ha="left")
    fig.subplots_adjust(left=0.04, right=0.99, top=0.93, bottom=0.06, hspace=0.22, wspace=0.18)
    fig.savefig(f"{HERE}/m15_cmd_masses_{run}.png", dpi=110, facecolor="white")
    print("saved", run)
