#!/usr/bin/env python3
"""A5 statistics audit: ../stats_profiles.png from profiles.csv and ../stats_table.csv (a5_stats.py).

Panels 1-9 (one per cluster): the per-age best-KS profile of every fit in null-sd units, z(age) = (min KS over runs at
that age - null mean) / null sd, against age - reference age (Ying 2025 Table 7 2D-KS age; NGC 6791: the DSEP3 "New"
strict posterior age).  Colour = isochrone family, line style = prior box variant.  Bars under the curves: strict
posterior mean +- sd of each fit, and the reference age +- its sd (black).  Panel 10: z of the best fit at the oldest
grid age, the diagnostic that separates the fits that agree with Ying (or W with DSEP3) from those that do not.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

W = os.path.dirname(os.path.abspath(__file__))
AUD = os.path.dirname(W)
tab = pd.read_csv(f"{AUD}/stats_table.csv").set_index("key")
prof = pd.read_csv(f"{W}/profiles.csv")

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
FAM = {"W": "#257de0", "DSEP": "#f47230", "Ying": "#00b894"}
STY = {  # key: (family, dashed?, legend label)
    "M15_W": ("W", False, "W, Ying box (E>=0.08)"), "M15_W_grid": ("W", True, "W, whole grid"),
    "M15_D4": ("DSEP", False, "DSEP4, Ying box"), "M15_D4_grid": ("DSEP", True, "DSEP4, whole grid"),
    "M15_yi": ("Ying", False, "Ying iso, E 0-0.12"), "M15_yi_yingbox": ("Ying", True, "Ying iso, E>=0.08"),
    "Tuc_W": ("W", False, "W (D17 box)"), "Tuc_D4": ("DSEP", False, "DSEP4 (D17 box)"),
    "NGC4147_W": ("W", False, "W"), "NGC4147_yi": ("Ying", False, "Ying iso"),
    "NGC5053_W": ("W", False, "W"), "NGC5466_W": ("W", False, "W"), "NGC6362_W": ("W", False, "W"),
    "M55_W": ("W", False, "W"), "M30_W": ("W", False, "W"), "NGC6791_W14feh": ("W", False, "W14feh (KTTAU 0/5)"),
    "NGC6791_New": ("DSEP", False, "DSEP3 New (KTTAU 0/5)"),
}
PANELS = [("M15", ["M15_W", "M15_W_grid", "M15_D4", "M15_D4_grid", "M15_yi", "M15_yi_yingbox"]),
          ("47 Tuc", ["Tuc_W", "Tuc_D4"]), ("NGC 4147", ["NGC4147_W", "NGC4147_yi"]), ("NGC 5053", ["NGC5053_W"]),
          ("NGC 5466", ["NGC5466_W"]), ("NGC 6362", ["NGC6362_W"]), ("M55", ["M55_W"]), ("M30", ["M30_W"]),
          ("NGC 6791", ["NGC6791_W14feh", "NGC6791_New"])]
REF = {"M15": (13.39, 0.39, "Ying 13.39"), "47 Tuc": (11.76, 0.76, "Ying 11.76"), "NGC 4147": (12.48, 0.54, "Ying 12.48"),
       "NGC 5053": (13.14, 0.54, "Ying 13.14"), "NGC 5466": (11.82, 0.73, "Ying 11.82"),
       "NGC 6362": (11.61, 0.98, "Ying 11.61"), "M55": (12.22, 0.56, "Ying 12.22"), "M30": (12.57, 0.54, "Ying 12.57"),
       "NGC 6791": (float(tab.loc["NGC6791_New", "age_k3"]), float(tab.loc["NGC6791_New", "age_sd_k3"]), "DSEP3 New 8.53")}
YMIN, YMAX, CLIP = -5.2, 14.5, 10.0

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK})
fig, axes = plt.subplots(4, 3, figsize=(15, 16.5))
for ax, (title, keys) in zip(axes.flat, PANELS):
    ref, ref_sd, ref_lab = REF[title]
    for k in (1, 2, 3):
        ax.axhline(k, color=GRID if k < 3 else AXIS, lw=1.0 if k < 3 else 1.2, ls="-" if k < 3 else "--", zorder=0)
    ax.text(0.99, 3.08, "3 sd cut", color=INK2, fontsize=7, ha="right", va="bottom", transform=ax.get_yaxis_transform())
    ax.axhline(0, color=GRID, lw=1.0, zorder=0)
    ax.axvline(0, color=INK2, lw=0.8, ls=":", zorder=0)
    for j, key in enumerate(keys):
        fam, dashed, lab = STY[key]
        p = prof[prof.key == key].sort_values("age")
        ax.plot(p.age - ref, p.z.clip(upper=CLIP), color=FAM[fam], lw=2.0, ls=(0, (4, 2.5)) if dashed else "-",
                label=f"{lab}: {tab.loc[key, 'age_k3']:.2f} +- {tab.loc[key, 'age_sd_k3']:.2f}", zorder=3)
        # oldest-age point: ring marker (the separating diagnostic)
        ax.plot(p.age.iloc[-1] - ref, min(p.z.iloc[-1], CLIP), "o", ms=6, mfc="white", mec=FAM[fam], mew=1.8, zorder=4)
        # strict posterior mean +- sd
        yb = -1.6 - 0.55 * j
        m, s = tab.loc[key, "age_k3"] - ref, tab.loc[key, "age_sd_k3"]
        ax.plot([m - s, m + s], [yb, yb], color=FAM[fam], lw=2.0, ls=(0, (4, 2.5)) if dashed else "-", solid_capstyle="round")
        ax.plot(m, yb, "D", ms=5, color=FAM[fam], mec="white", mew=1.0, zorder=5)
    yb = -1.6 - 0.55 * len(keys)
    ax.plot([-ref_sd, ref_sd], [yb, yb], color=INK, lw=2.0, solid_capstyle="round")
    ax.plot(0, yb, "D", ms=5, color=INK, mec="white", mew=1.0)
    ax.text(ref_sd + 0.15, yb, ref_lab, color=INK, fontsize=7, va="center")
    ax.set_ylim(YMIN, YMAX)
    ax.set_yticks(range(-4, 11, 2))
    ax.axhspan(CLIP, YMAX, color="white", zorder=2)
    ax.text(-6.4, CLIP - 0.1, "curves clipped at 10", fontsize=6.5, color=INK2, va="top")
    ax.set_xlim(-6.5, 6.5)
    ax.set_title(f"{title}   (N = {int(tab.loc[keys[0], 'N_fit_stars']):,} fit stars, null sd {tab.loc[keys[0], 'null_sd']:.4f})",
                 fontsize=9.5, loc="left")
    ax.set_xlabel(f"age - {ref_lab.split()[0] if title != 'NGC 6791' else 'DSEP3 New posterior'} age (Gyr)")
    ax.set_ylabel("best KS at each age, null sd above null mean")
    ax.grid(False)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    leg = ax.legend(loc="upper center", fontsize=6.8, frameon=False, ncol=2 if len(keys) > 3 else 1, title="fit: strict age +- sd (Gyr)",
                    title_fontsize=6.8, handlelength=2.6)
    leg.get_title().set_color(INK2)

# panel 9: z at the oldest grid age, by group
ax = axes.flat[9]
for a_ in axes.flat[10:]:
    a_.axis("off")
groups = [("agrees (Ying, or W with DSEP3)", ["Tuc_D4", "Tuc_W", "NGC5466_W", "NGC6791_W14feh", "NGC4147_yi"]),
          ("disagrees with Ying", ["NGC4147_W", "M55_W", "M30_W", "M15_W_grid", "M15_W", "NGC6362_W"]),
          ("other / ambiguous", ["NGC5053_W", "M15_D4", "M15_D4_grid", "M15_yi", "M15_yi_yingbox"])]
NAME = {"Tuc_D4": "47 Tuc DSEP4", "Tuc_W": "47 Tuc W", "NGC5466_W": "NGC 5466 W", "NGC6791_W14feh": "NGC 6791 W14feh",
        "NGC4147_yi": "NGC 4147 Ying iso", "NGC4147_W": "NGC 4147 W", "M55_W": "M55 W", "M30_W": "M30 W", "M15_W_grid": "M15 W (grid)",
        "M15_W": "M15 W (Ying box)", "NGC6362_W": "NGC 6362 W", "NGC5053_W": "NGC 5053 W", "M15_D4": "M15 DSEP4 (Ying box)",
        "M15_D4_grid": "M15 DSEP4 (grid)", "M15_yi": "M15 Ying iso (E 0-0.12)", "M15_yi_yingbox": "M15 Ying iso (E>=0.08)"}
y, ticks, labels = 0, [], []
for gname, keys in groups:
    ax.text(-0.3, y - 0.15, gname, fontsize=7.5, color=INK, weight="bold", va="bottom")
    y -= 1
    for key in keys:
        fam, dashed, _ = STY[key]
        zt = tab.loc[key, "z_at_grid_top"]
        ax.plot([0, min(zt, 12)], [y, y], color=GRID, lw=1.0, zorder=1)
        ax.plot(min(zt, 12), y, "o", ms=7, color=FAM[fam] if not dashed else "white", mec=FAM[fam], mew=1.8, zorder=3)
        ax.text(min(zt, 12) + 0.5, y, f"{zt:.1f} @ {tab.loc[key, 'age_grid_max']:.0f} Gyr" + (" (>12)" if zt > 12 else ""),
                fontsize=6.8, color=INK2, va="center")
        ticks.append(y)
        labels.append(NAME[key])
        y -= 1
    y -= 0.4
ax.axvline(3, color=AXIS, lw=1.2, ls="--")
ax.set_yticks(ticks)
ax.set_yticklabels(labels, fontsize=7.2)
ax.set_xlim(-0.3, 15)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlabel("best fit at the oldest grid age: null sd above null mean")
ax.set_title("old ages rejected? (3 sd cut dashed)", fontsize=9.5, loc="left")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
fig.suptitle("2D-KS age profiles of every fit (A5 statistics audit; colour: W blue, DSEP4/DSEP3 orange, Ying's isochrones aqua; "
             "dashed: alternative box). Rings: oldest grid age. Diamonds+bars: strict posterior mean +- sd; black: reference.",
             fontsize=9.5, color=INK, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.975))
fig.savefig(f"{AUD}/stats_profiles.png", dpi=130)
print(f"{AUD}/stats_profiles.png")
