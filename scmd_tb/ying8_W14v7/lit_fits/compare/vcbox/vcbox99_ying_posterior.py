"""M30_VCBOX99 strict posterior against Ying's own isochrones (M30_yingiso) and Ying et al. 2025 Table 7 (2D K-S row).

2026-12-26. Three things on one set of axes (age, distance modulus, reddening, [Fe/H]):
- M30_VCBOX99: our W ext + age head v8 isochrones in Ying's recipe (his Z, V&C colours, PDMF -0.80, binary 0.012), his box
  (mu606 14.60-14.90, E 0-0.10), his ages (8.0-16.0), 1000 sets fitted, 2D KS at the 99th percentile (his statistic).
- M30_yingiso: his own Zenodo isochrones (tests/convert_ying_iso.py) through our pipeline, his ages, 996 of his 1000 sets
  (4 sets lost one grid unit each), the literature distance grid mu606 14.26-15.19, 2D KS at the 95th percentile (2026-12-12).
- Ying 2025 published values: only mean +- sd are public, so they are drawn as a Gaussian with that mean and sd, and the
  figure says so. It is not his posterior.
Reads posterior_strict/hist_*.csv and posterior_summary.csv of each refined fit. Output: vcbox99_ying_posterior.png here.
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FITS = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits")
INK, MUTED, RULE = "#1a1a1a", "#5f5e5a", "#d9d8d4"
SERIES = [  # colours as in vcbox_posterior.py (validated order; each fit keeps its colour across figures)
    ("M30_VCBOX99", "Our W8 isochrones, his recipe and box, KS at the 99th percentile (his statistic)", "#257de0", "bars"),
    ("M30_yingiso", "His own isochrones in our pipeline, literature distance grid, KS at the 95th percentile", "#00b894", "step"),
]
YING = {"age": (12.57, 0.54), "dm": (14.81, 0.06), "ebv": (0.03, 0.01), "feh": (-2.20, 0.10)}  # Table 7, NGC 7099, 2D K-S
BOX = {"age": (8.0, 16.0), "dm": (14.60, 14.90), "ebv": (0.0, 0.10)}   # his grid (global_var.py define_range)
PANELS = [("age", "Age (Gyr)", (10.0, 16.6)), ("dm", r"Distance modulus $\mu_{606}$", (14.50, 15.20)),
          ("ebv", "E(F606W$-$F814W)", (-0.005, 0.075)), ("feh", "[Fe/H]", (-2.60, -1.95))]
LEG = {"age": ("upper left", 0.0), "dm": ("upper left", 0.0), "ebv": ("upper right", 1.0), "feh": ("upper left", 0.0)}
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


fig, axes = plt.subplots(1, 4, figsize=(17, 5.0), gridspec_kw=dict(width_ratios=[1.45, 1, 1, 1]))
H = {}
for ax, (par, xlabel, xlim) in zip(axes, PANELS):
    top, arts, labs = 0, [], []
    for fit, label, col, kind in SERIES:
        c, d, w = hist(fit, par)
        s = summary(fit).loc[par]
        if kind == "bars":
            art = ax.bar(c, d, width=w * 0.82, color=col, alpha=0.9, linewidth=0, zorder=2)
        else:
            art = ax.stairs(d, np.r_[c - w / 2, c[-1] + w / 2], color=col, linewidth=2, zorder=3)
        H.setdefault(fit, art); arts.append(art); labs.append(f"{s['mean']:{FMT[par]}} $\\pm$ {s['std']:{FMT[par]}}")
        top = max(top, d.max())
    m, sd = YING[par]
    x = np.linspace(*xlim, 600)
    g = np.exp(-0.5 * ((x - m) / sd) ** 2) / (sd * np.sqrt(2 * np.pi))
    art, = ax.plot(x, g, color=INK, linewidth=1.6, linestyle=(0, (5, 2.5)), zorder=4)
    H.setdefault("ying", art); arts.append(art); labs.append(f"{m:g} $\\pm$ {sd:g}")
    top = max(top, g.max())
    if par in BOX:
        lo, hi = BOX[par]
        if par == "age":
            ax.axvspan(hi, xlim[1], color=RULE, alpha=0.5, linewidth=0, zorder=0)
            ax.text(hi + 0.06, top * 0.98, "beyond his\nisochrones", color=MUTED, fontsize=8.5, va="top")
        else:
            for xb in (lo, hi):
                if xlim[0] < xb < xlim[1]:
                    ax.axvline(xb, ymax=0.70, color=MUTED, linewidth=1, linestyle=(0, (2, 3)), zorder=1)
            if par == "dm":
                ax.text(hi + 0.006, top * 0.98, "his box", color=MUTED, fontsize=8.5, ha="left", va="top")
    loc, x0 = LEG[par]
    ax.legend(arts, labs, loc=loc, frameon=False, fontsize=8.5, labelcolor=INK, handlelength=1.6,
              bbox_to_anchor=(x0, 1.0), borderaxespad=0)
    ax.set_xlim(*xlim); ax.set_ylim(0, top * 1.42); ax.set_yticks([])
    ax.set_xlabel(xlabel, color=INK)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.spines[["top", "right", "left"]].set_visible(False); ax.spines["bottom"].set_color(MUTED)

axes[0].set_ylabel("posterior density", color=INK)
n = {f: (int(summary(f).loc["age", "runs"]), int(len(open(f"{FITS}/{f}/runs.txt").read().split()))) for f, *_ in SERIES}
fig.legend([H[f] for f, *_ in SERIES] + [H["ying"]],
           [f"{lab}: {n[f][0]} of {n[f][1]} sets pass" for f, lab, *_ in SERIES] +
           ["Ying 2025 published (Table 7, 2D K-S row), drawn as a Gaussian from his mean $\\pm$ sd: not his posterior, "
            "which is not public"],
           loc="upper left", ncol=1, frameon=False, fontsize=9.5, bbox_to_anchor=(0.005, 0.95), labelcolor=INK)
v, y = summary("M30_VCBOX99").loc["age"], summary("M30_yingiso").loc["age"]
fig.suptitle(f"M30 age: our isochrones in his recipe {v['mean']:.2f} $\\pm$ {v['std']:.2f} Gyr, his isochrones in our "
             f"pipeline {y['mean']:.2f} $\\pm$ {y['std']:.2f}, his paper 12.57 $\\pm$ 0.54", x=0.01, ha="left", y=0.995,
             fontsize=12, color=INK)
fig.text(0.01, 0.015, "Strict posterior: lowest-KS cell per (set, age), cut at the bootstrap null mean + 3 sd, weighted by the "
         "null density; flat over sets. Dotted lines: edges of his distance and reddening box.", fontsize=8.5, color=MUTED)
fig.subplots_adjust(left=0.025, right=0.99, top=0.73, bottom=0.16, wspace=0.07)
out = os.path.join(HERE, "vcbox99_ying_posterior.png")
fig.savefig(out, dpi=130, facecolor="white"); print(out)
