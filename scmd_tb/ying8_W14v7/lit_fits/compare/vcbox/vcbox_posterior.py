"""M30_VCBOX strict posterior (age, distance modulus, reddening) against Ying et al. 2025 Table 7 (2D K-S row) and two
other M30 fits.

2026-12-25. M30_VCBOX = Ying's recipe with our W ext + age head v8 isochrones on all 1000 sets: his Z, V&C colours, his box
(mu606 14.60-14.90, E 0-0.10), his ages (8.0-16.0 every 0.2), PDMF -0.80, binary 0.012. Reads posterior_strict/hist_*.csv
of each refined fit (probability per bin) and plots density. Ying's published values are summary numbers, drawn as a point
with its 1 sigma bar, not as a curve. Output: vcbox_posterior.png next to this script.
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FITS = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits")
INK, MUTED, RULE = "#1a1a1a", "#5f5e5a", "#d9d8d4"
SERIES = [  # fixed categorical order (validated: dataviz validate_palette.js, light surface)
    ("M30_VCBOX", "W8, his recipe and box, 1000 sets", "#257de0", "bars"),
    ("M30_W8", "W8, MIST, literature grid, ages to 17", "#f47230", "step"),
    ("M30_yingiso", "Ying's own isochrones, literature grid", "#00b894", "step"),
]
YING = {"age": (12.57, 0.54), "dm": (14.81, 0.06), "ebv": (0.03, 0.01)}   # Ying et al. 2025 Table 7, NGC 7099, 2D K-S row
# (his Voronoi-binning row: 12.62 +- 0.59, -2.23, 14.82 +- 0.05, 0.03 +- 0.01)
BOX = {"age": (8.0, 16.0), "dm": (14.60, 14.90), "ebv": (0.0, 0.10)}      # his grid (global_var.py define_range; 41 ages)
PANELS = [("age", "Age (Gyr)", (10.0, 17.2)), ("dm", r"Distance modulus $\mu_{606}$", (14.40, 15.00)),
          ("ebv", "E(F606W$-$F814W)", (-0.005, 0.075))]


def hist(fit, par):
    h = pd.read_csv(f"{FITS}/{fit}_refined/posterior_strict/hist_{par}.csv")
    c, p = h.center.to_numpy(), h.probability.to_numpy()
    if par == "age":   # ages sit on a 0.2 Gyr grid in 0.1 Gyr bins: merge each grid bin with the empty one after it
        c, p = c[::2], np.add.reduceat(p, np.arange(0, len(p), 2))
    w = np.median(np.diff(c))
    return c, p / p.sum() / w, w


def summary(fit):
    s = pd.read_csv(f"{FITS}/{fit}_refined/posterior_strict/posterior_summary.csv").set_index("parameter")
    return s


fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw=dict(width_ratios=[1.5, 1, 1]))
for ax, (par, xlabel, xlim) in zip(axes, PANELS):
    top = 0
    for fit, label, col, kind in SERIES:
        c, d, w = hist(fit, par)
        a = summary(fit).loc["age"]
        label = f"{label}: {a['mean']:.2f} $\\pm$ {a['std']:.2f} Gyr"
        if kind == "bars":
            ax.bar(c, d, width=w * 0.82, color=col, alpha=0.9, linewidth=0, label=label, zorder=2)
        else:
            e = np.r_[c - w / 2, c[-1] + w / 2]
            ax.stairs(d, e, color=col, linewidth=2, label=label, zorder=3)
        top = max(top, d.max())
    lo, hi = BOX[par]
    if par != "age":
        for x in (lo, hi):
            ax.axvline(x, color=MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
    else:
        ax.axvspan(hi, xlim[1], color=RULE, alpha=0.5, linewidth=0, zorder=0)
        ax.text(hi + 0.08, top * 1.33, "beyond his\nisochrones", color=MUTED, fontsize=8.5, va="top")
    m, s = YING[par]
    y = top * 1.13
    ax.errorbar([m], [y], xerr=[s], fmt="o", color=INK, ms=6, capsize=3, elinewidth=1.5, zorder=4)
    ax.text(m, y + top * 0.05, f"Ying 2025 (2D K-S): {m:g} $\\pm$ {s:g}", color=INK, fontsize=8.5, ha="center", va="bottom")
    ax.set_xlim(*xlim); ax.set_ylim(0, top * 1.38); ax.set_yticks([])
    ax.set_xlabel(xlabel, color=INK)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.spines[["top", "right", "left"]].set_visible(False); ax.spines["bottom"].set_color(MUTED)
    if par == "dm":
        ax.text(lo + 0.005, top * 1.36, "his box", color=MUTED, fontsize=8.5, ha="left", va="top")

v = summary("M30_VCBOX")
axes[0].set_title(f"M30_VCBOX strict: {v.loc['age', 'mean']:.2f} $\\pm$ {v.loc['age', 'std']:.2f} Gyr "
                  f"(median {v.loc['age', 'median']:.2f}), {int(v.loc['age', 'runs'])} of 1000 sets pass the null cut",
                  fontsize=10, color=INK, loc="left")
axes[0].set_ylabel("posterior density", color=INK)
h, l = axes[0].get_legend_handles_labels()
k = [[x[1] for x in SERIES].index(t.split(":")[0]) for t in l]; h, l = [h[i] for i in sorted(range(len(l)), key=k.__getitem__)], sorted(l, key=lambda t: k[l.index(t)])
fig.legend(h, l, loc="upper left", ncol=3, frameon=False, fontsize=9.5, bbox_to_anchor=(0.005, 0.93), labelcolor=INK)
fig.suptitle("M30 posteriors (strict null cut): our W8 isochrones in Ying's recipe vs his published fit", x=0.01, ha="left",
             y=0.995, fontsize=12, color=INK)
fig.subplots_adjust(left=0.03, right=0.99, top=0.76, bottom=0.13, wspace=0.08)
out = os.path.join(HERE, "vcbox_posterior.png")
fig.savefig(out, dpi=130, facecolor="white"); print(out)
