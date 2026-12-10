#!/usr/bin/env python3
"""Age table (PNG): our sCMD ages (strict posterior, mean +- sd) next to Ying et al. 2025 Table 7 (2D KS),
for the eight clusters of his paper plus NGC 6791. Every number is read from its result file; NGC 6791 rows are fits of the
DSEP 8.3 Gyr mock CMD (mock-recovery test), not of the real stars.
    age_table.py   -> age_table.png (this folder)"""
import os
import re

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
E = f"{B}/ying8_W14v7"


def post(grid, variant):
    """(mean, sd) of the age posterior, or None if not there yet."""
    f = f"{grid}/posterior_{variant}/posterior_summary.csv"
    if not os.path.exists(f):
        return None
    t = pd.read_csv(f).set_index("parameter")
    return float(t.loc["age", "mean"]), float(t.loc["age", "std"])


def nsets(grid):
    f = f"{grid}/runs.txt"
    return sum(1 for _ in open(f)) if os.path.exists(f) else None


def ngc6791():
    """OG, New (DSEP3 physics on) and W v1.4 ([Fe/H] for our Z) from the six-way comparison (strict rule only)."""
    s = open("/dartfs-hpc/scratch/f007058/scmd_6way_comparison.txt").read()
    age = re.search(r"^Age \(Gyr\)\s+(.*)$", s, re.M).group(1)
    vals = re.findall(r"([\d.]+) \+/- ([\d.]+)", age)          # OG, New, Emul, W, W14, W14feh
    kept = dict(re.findall(r"^(\w+)\s+[\d,]+\s+(\d+)\s+[\d.]+\s", s, re.M))
    return {"OG": (vals[0], kept["OG"]), "New": (vals[1], kept["New"]), "W14feh": (vals[5], kept["W14feh"])}


# (cluster, [Fe/H] prior, model label, grid dir, strict variant, shifted variant, Ying 2D KS, note)
ROWS = [
    ("M15 (NGC 7078)", "-2.27", "DSEP4, Monte Carlo on", f"{B}/m15_final_mc_refined", "strict_yingbox", "shifted_yingbox", "13.39 ± 0.39", ""),
    ("", "", "W v1.4", f"{B}/m15_final_W14v7_1000_refined", "strict_yingbox", "shifted_yingbox", "", "a"),
    ("M30 (NGC 7099)", "-2.31", "W v1.4", f"{E}/fits/M30_refined", "strict", "shifted", "12.57 ± 0.54", ""),
    ("M55 (NGC 6809)", "-1.90", "W v1.4", f"{E}/fits/M55_refined", "strict", "shifted", "12.22 ± 0.56", ""),
    ("NGC 4147", "-1.82", "W v1.4", f"{E}/fits/NGC4147_refined", "strict", "shifted", "12.48 ± 0.54", ""),
    ("", "", "Ying's isochrones, our pipeline", f"{E}/fits/NGC4147_yingiso_refined", "strict", "shifted", "", "b"),
    ("NGC 5053", "-2.25", "W v1.4", f"{E}/fits/NGC5053_refined", "strict", "shifted", "13.14 ± 0.54", "c"),
    ("NGC 5466", "-2.00", "W v1.4", f"{E}/fits/NGC5466_refined", "strict", "shifted", "11.82 ± 0.73", ""),
    ("47 Tuc (NGC 104)", "-0.77", "DSEP4, Monte Carlo on", f"{B}/tuc_final_mc_refined", "strict_D17", "shifted_D17", "11.76 ± 0.76", ""),
    ("", "", "W v1.4", f"{B}/tuc_final_W14v7_refined", "strict_D17", "shifted_D17", "", ""),
    ("NGC 6362", "-1.08", "W v1.4", f"{E}/fits/NGC6362_refined", "strict", "shifted", "11.61 ± 0.98", "d"),
]


def fmt(v):
    return "running" if v is None else f"{v[0]:.2f} ± {v[1]:.2f}"


table = []
for cl, feh, model, g, sv, hv, ying, note in ROWS:
    n = nsets(g)
    table.append([cl, feh, f"{model}" + (f"  ({n})" if n else ""), fmt(post(g, sv)), ying, ""])
g6791 = ngc6791()
for i, (lab, key) in enumerate((("OG isochrones", "OG"), ("DSEP3 (dsepX_fixed), physics on", "New"),
                                ("W v1.4", "W14feh"))):
    (m, s), k = g6791[key]
    # these fits are of the DSEP mock CMD (input 8.3 Gyr, DM 13.28, E(B-V) 0.20; Dufresne+2026 mock-recovery test),
    # which every NGC 6791 pipeline reads as its "observed" file -- not of the real Gaia stars
    table.append(["NGC 6791 mock" if i == 0 else "", "+0.30" if i == 0 else "", f"{lab}  ({k})", f"{float(m):.2f} ± {float(s):.2f}",
                  "input age 8.3 (not real data)" if i == 0 else "", ""])

INK, MUTED, RULE, BAND = "#1a1a1a", "#5f5e5a", "#d9d8d4", "#f4f3f0"
cols = ["Cluster", "[Fe/H]", "Isochrones (sets)", "Our age (strict)", "Ying 2025, 2D KS", ""]
xs = [0.012, 0.195, 0.275, 0.60, 0.775, 0.955]
nrow = len(table)
fig_h = 0.42 * (nrow + 2) + 0.4
fig, ax = plt.subplots(figsize=(12, fig_h))
ax.set_axis_off()
ax.set_xlim(0, 1)
ax.set_ylim(0, nrow + 2)
y0 = nrow + 1.2
ax.text(0.012, nrow + 1.85, "Absolute ages (Gyr): our sCMD fits vs Ying et al. 2025", fontsize=14, weight="bold", color=INK, va="center")
for x, c in zip(xs, cols):
    ax.text(x, y0, c, fontsize=10.5, weight="bold", color=INK, va="center")
ax.plot([0.005, 0.995], [y0 - 0.45] * 2, color=INK, lw=1)
group = -1
for i, r in enumerate(table):
    y = y0 - 1 - i
    if r[0]:
        group += 1
        if i:
            ax.plot([0.005, 0.995], [y + 0.5] * 2, color=RULE, lw=0.8)
    if group % 2 == 1:
        ax.add_patch(plt.Rectangle((0.005, y - 0.5), 0.99, 1.0, color=BAND, zorder=0, lw=0))
    for j, (x, v) in enumerate(zip(xs, r)):
        ax.text(x, y, v, fontsize=10.5, color=MUTED if (j == 2 or v in ("running", "—") or j == 5) else INK, va="center",
                weight="bold" if j == 0 else "normal")
ax.plot([0.005, 0.995], [y0 - 0.5 - nrow] * 2, color=INK, lw=1)
notes = []
for k, t in enumerate(notes):
    ax.text(0.012, y0 - 1.15 - nrow - 0.42 * k, t, fontsize=8.6, color=MUTED, va="center")
fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
ax.set_ylim(y0 - 0.8 - nrow, nrow + 2.2)
out = f"{E}/age_table.png"
fig.savefig(out, dpi=170, facecolor="white")
print(out)
for r in table:
    print(" | ".join(r))
