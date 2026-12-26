"""M30_VCBOX99 strict posterior (age, distance modulus, reddening, [Fe/H]) against Ying et al. 2025 Table 7 (2D K-S row).

2026-12-26. M30_VCBOX99 = M30_VCBOX (Ying's recipe with our W ext + age head v8 isochrones on all 1000 sets: his Z, V&C
colours, his box mu606 14.60-14.90 / E 0-0.10, his ages 8.0-16.0, PDMF -0.80, binary 0.012) with the 2D KS taken at the 99th
percentile of |ECDF diff|, as his vorbin_chi2.py does. M30_VCBOX (95th percentile, ours) is drawn as a line for comparison.
Reads posterior_strict/hist_*.csv of each refined fit (probability per bin) and plots density. Ying's published values are
summary numbers, drawn as a point with its 1 sigma bar, not as a curve. Output: vcbox99_posterior.png next to this script;
with --only99, vcbox99_only_posterior.png (the 99th-percentile fit alone, its 16-84% range shaded).
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FITS = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits")
INK, MUTED, RULE = "#1a1a1a", "#5f5e5a", "#d9d8d4"
SERIES = [  # first two slots of the validated order used in vcbox_posterior.py
    ("M30_VCBOX99", "KS at the 99th percentile (his statistic)", "#257de0", "bars"),
    ("M30_VCBOX", "KS at the 95th percentile (ours)", "#f47230", "step"),
]
YING = {"age": (12.57, 0.54), "dm": (14.81, 0.06), "ebv": (0.03, 0.01), "feh": (-2.20, 0.10)}  # Table 7, NGC 7099, 2D K-S
BOX = {"age": (8.0, 16.0), "dm": (14.60, 14.90), "ebv": (0.0, 0.10)}   # his grid (global_var.py define_range)
PANELS = [("age", "Age (Gyr)", (10.0, 16.6)), ("dm", r"Distance modulus $\mu_{606}$", (14.55, 14.95)),
          ("ebv", "E(F606W$-$F814W)", (-0.005, 0.075)), ("feh", "[Fe/H]", (-2.50, -1.95))]
LEG = {"age": ("upper right", 1.0), "dm": ("upper left", 0.14), "ebv": ("upper right", 1.0), "feh": ("upper left", 0.0)}
HANDLES = {}
ONLY = "--only99" in sys.argv
if ONLY:
    SERIES = SERIES[:1]
UNIT = {"age": " Gyr", "dm": "", "ebv": "", "feh": ""}
FMT = {"age": ".2f", "dm": ".2f", "ebv": ".3f", "feh": ".2f"}


def hist(fit, par):
    h = pd.read_csv(f"{FITS}/{fit}_refined/posterior_strict/hist_{par}.csv")
    c, p = h.center.to_numpy(), h.probability.to_numpy()
    if par == "age":   # ages sit on a 0.2 Gyr grid in 0.1 Gyr bins: merge each grid bin with the empty one after it
        c, p = c[::2], np.add.reduceat(p, np.arange(0, len(p), 2))
    w = np.median(np.diff(c))
    return c, p / p.sum() / w, w


def summary(fit):
    return pd.read_csv(f"{FITS}/{fit}_refined/posterior_strict/posterior_summary.csv").set_index("parameter")


fig, axes = plt.subplots(1, 4, figsize=(17, 4.8), gridspec_kw=dict(width_ratios=[1.45, 1, 1, 1]))
for ax, (par, xlabel, xlim) in zip(axes, PANELS):
    top, arts = 0, []
    for fit, label, col, kind in SERIES:
        c, d, w = hist(fit, par)
        s = summary(fit).loc[par]
        lab = f"{s['mean']:{FMT[par]}} $\\pm$ {s['std']:{FMT[par]}}"
        if kind == "bars":
            art = ax.bar(c, d, width=w * 0.82, color=col, alpha=0.9, linewidth=0, label=lab, zorder=2)
        else:
            art = ax.stairs(d, np.r_[c - w / 2, c[-1] + w / 2], color=col, linewidth=2, label=lab, zorder=3)
        HANDLES.setdefault(fit, art); arts.append(art)
        if ONLY:   # 16-84% range and median of this fit
            ax.axvspan(s["p16"], s["p84"], ymax=0.74, color=RULE, alpha=0.55, linewidth=0, zorder=0)
            ax.axvline(s["median"], ymax=0.74, color=INK, linewidth=1, zorder=3)
        top = max(top, d.max())
    if par in BOX:
        lo, hi = BOX[par]
        if par == "age":
            if ONLY:   # hatched, so it is not read as the shaded 16-84% range
                ax.axvspan(hi, xlim[1], facecolor="none", edgecolor=RULE, hatch="///", linewidth=0, zorder=0)
            else:
                ax.axvspan(hi, xlim[1], color=RULE, alpha=0.5, linewidth=0, zorder=0)
            ax.text(hi + 0.06, top * 1.0, "beyond his\nisochrones", color=MUTED, fontsize=8.5, va="top")
        else:
            for x in (lo, hi):
                if xlim[0] < x < xlim[1]:
                    ax.axvline(x, color=MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
            if par == "dm":
                ax.text(lo + 0.004, top * 0.98, "his box", color=MUTED, fontsize=8.5, ha="left", va="top")
    m, s = YING[par]
    y = top * 1.32
    ax.errorbar([m], [y], xerr=[s], fmt="o", color=INK, ms=6, capsize=3, elinewidth=1.5, zorder=4)
    ax.text(m, y + top * 0.07, f"Ying 2025: {m:g} $\\pm$ {s:g}", color=INK, fontsize=8.5, ha="center", va="bottom")
    loc, x0 = LEG[par]
    ax.legend(arts, [a.get_label() for a in arts], loc=loc, frameon=False, fontsize=8.5, labelcolor=INK, handlelength=1.2,
              bbox_to_anchor=(x0, 0.80), borderaxespad=0)
    ax.set_xlim(*xlim); ax.set_ylim(0, top * 1.55); ax.set_yticks([])
    ax.set_xlabel(xlabel, color=INK)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.spines[["top", "right", "left"]].set_visible(False); ax.spines["bottom"].set_color(MUTED)

v, v95 = summary("M30_VCBOX99"), summary("M30_VCBOX")
axes[0].set_ylabel("posterior density", color=INK)
if not ONLY:
  fig.legend([HANDLES[x[0]] for x in SERIES], [f"{x[1]}: {int(summary(x[0]).loc['age', 'runs'])} of 1000 sets pass" for x in SERIES], loc="upper left",
           ncol=2, frameon=False, fontsize=9.5, bbox_to_anchor=(0.005, 0.925), labelcolor=INK)
fig.suptitle(f"M30, our W8 isochrones in Ying's recipe and box: age {v.loc['age', 'mean']:.2f} $\\pm$ "
             f"{v.loc['age', 'std']:.2f} Gyr (median {v.loc['age', 'median']:.2f}) with his 99th-percentile KS; "
             f"Ying 2025 2D K-S 12.57 $\\pm$ 0.54", x=0.01, ha="left", y=0.995, fontsize=12, color=INK)
fig.text(0.01, 0.015, "Strict posterior: lowest-KS cell per (set, age), cut at the bootstrap null mean + 3 sd, weighted by the "
         "null density; flat over sets. Black points: Ying et al. 2025 Table 7 (NGC 7099, 2D K-S row), summary values.",
         fontsize=8.5, color=MUTED)
fig.subplots_adjust(left=0.025, right=0.99, top=0.78, bottom=0.17, wspace=0.07)
if ONLY:
    fig.legend([HANDLES[SERIES[0][0]], plt.Rectangle((0, 0), 1, 1, color=RULE, alpha=0.55), plt.Line2D([], [], color=INK, lw=1)],
               [f"{SERIES[0][1]}: {int(v.loc['age', 'runs'])} of 1000 sets pass", "16-84% range", "median"],
               loc="upper left", ncol=3, frameon=False, fontsize=9.5, bbox_to_anchor=(0.005, 0.925), labelcolor=INK)
out = os.path.join(HERE, "vcbox99_only_posterior.png" if ONLY else "vcbox99_posterior.png")
fig.savefig(out, dpi=130, facecolor="white"); print(out)
