#!/usr/bin/env python3
"""M30 posteriors side by side: W v1.4 in Ying's colours (VandenBerg & Clem 2003 + Sirianni 2005; refit M30_WVC) vs
Ying's own isochrones (refit M30_yingiso). Same data, same 1000 physics sets, same literature grid (mu 14.26-15.19,
E 0-0.10), same statistics. Strict posterior (KS <= null mean + 3 sd, null-KDE weights, best cell per (run, age);
posterior_strict/posterior_weights.csv) for every panel; the age panel also shows the literature-prior posterior
(posterior_lit/hist_age.csv, column "prior") dashed. Reference bands: Ying et al. 2025 Table 7 (2D KS) and the
literature prior (lit_boxes/boxes.csv).
    m30_posterior_compare.py   -> m30_wvc_vs_yingiso_posteriors.png (this folder)"""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
R = 2.68
FITS = {"W v1.4 in Ying's colours": (f"{L}/fits/M30_WVC_refined", "#257de0"),
        "Ying's own isochrones": (f"{L}/fits/M30_yingiso_refined", "#f47230")}
YING = dict(age=(12.57, 0.54), mu=(14.81, 0.06), E=(0.03, 0.01))
b = pd.read_csv(f"{L}/../lit_boxes/boxes.csv").drop_duplicates("cluster").set_index("cluster").loc["M30"]
LIT = dict(mu0=(b.mu0, b.mu0_sd), E=(b.E68, b.E68_sd))
INK, MUTED, GRID, BAND = "#1a1a1a", "#5f5e5a", "#e6e5e1", "#d9d8d4"


def wstats(x, w):
    m = np.sum(w * x)
    return m, np.sqrt(np.sum(w * (x - m) ** 2))


data = {}
for lab, (d, col) in FITS.items():
    w = pd.read_csv(f"{d}/posterior_strict/posterior_weights.csv",
                    usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized", "FeH", "CMIXLA",
                             "simulation_id"])
    w["wt"] = w.P_KS_normalized / w.P_KS_normalized.sum()
    w["mu0"] = w.distance_modulus - R * w.extinction_ebv
    h = pd.read_csv(f"{d}/posterior_lit/hist_age.csv", usecols=["age", "prior"])
    data[lab] = (w, h, col)

panels = [("age_gyr", "Age (Gyr)", np.arange(7.95, 17.16, 0.2)), ("mu0", "Implied true modulus  μ − 2.68 E", np.arange(14.10, 15.10, 0.02)),
          ("extinction_ebv", "E(F606W − F814W)", np.arange(-0.0025, 0.1026, 0.005)), (None, None, None),
          ("FeH", "[Fe/H] of the physics set", np.arange(-2.70, -1.89, 0.03)), ("CMIXLA", "Mixing length α_MLT", np.arange(0.95, 2.56, 0.075))]
fig, axs = plt.subplots(2, 3, figsize=(15, 8.6))
for ax, (col, xl, bins) in zip(axs.flat, panels):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    if col is None:      # joint panel: age vs implied mu0 (the age-distance valley)
        for lab, (w, h, c) in data.items():
            s = 4 + 600 * w.wt / w.wt.max()
            ax.scatter(w.mu0, w.age_gyr + np.random.default_rng(1).uniform(-0.04, 0.04, len(w)), s=s, color=c, alpha=0.35,
                       linewidths=0)
        ax.axvspan(LIT["mu0"][0] - LIT["mu0"][1], LIT["mu0"][0] + LIT["mu0"][1], color=BAND, alpha=0.6, zorder=0, lw=0)
        ax.axvline(YING["mu"][0] - R * YING["E"][0], color=INK, lw=1, ls=":")
        ax.set_xlabel("Implied true modulus  μ − 2.68 E", color=INK, fontsize=10)
        ax.set_ylabel("Age (Gyr)", color=INK, fontsize=10)
        ax.set_xlim(14.10, 15.10)
        ax.set_title("Age vs distance (marker size = weight)", fontsize=10, color=INK, loc="left")
        continue
    for lab, (w, h, c) in data.items():
        y, e = np.histogram(w[col], bins=bins, weights=w.wt)
        ax.stairs(y / y.sum(), e, color=c, lw=2, label=lab)
        if col == "age_gyr":     # literature-prior posterior (hist on the 0.1 Gyr grid, rebinned to the same bins)
            yp, _ = np.histogram(h.age, bins=bins, weights=h.prior)
            ax.stairs(yp / max(yp.sum(), 1e-12), e, color=c, lw=1.2, ls="--")
    ax.set_xlabel(xl, color=INK, fontsize=10)
    ax.set_yticks([])
    if col == "age_gyr":
        ax.axvspan(YING["age"][0] - YING["age"][1], YING["age"][0] + YING["age"][1], color=BAND, alpha=0.6, zorder=0, lw=0)
        ax.set_title("Age: solid strict, dashed literature prior; band = Ying 2025 T7", fontsize=10, color=INK, loc="left")
    elif col == "mu0":
        ax.axvspan(LIT["mu0"][0] - LIT["mu0"][1], LIT["mu0"][0] + LIT["mu0"][1], color=BAND, alpha=0.6, zorder=0, lw=0)
        ax.axvline(YING["mu"][0] - R * YING["E"][0], color=INK, lw=1, ls=":")
        ax.set_title("Distance: band = literature prior, dotted = Ying T7", fontsize=10, color=INK, loc="left")
    elif col == "extinction_ebv":
        ax.axvspan(LIT["E"][0] - LIT["E"][1], LIT["E"][0] + LIT["E"][1], color=BAND, alpha=0.6, zorder=0, lw=0)
        ax.axvline(YING["E"][0], color=INK, lw=1, ls=":")
        ax.set_title("Reddening: band = literature prior, dotted = Ying T7", fontsize=10, color=INK, loc="left")
    elif col == "FeH":
        ax.set_title("[Fe/H] of the passing sets", fontsize=10, color=INK, loc="left")
    else:
        ax.set_title("Mixing length of the passing sets", fontsize=10, color=INK, loc="left")
h1, l1 = axs[0, 0].get_legend_handles_labels()
fig.legend(h1, l1, loc="upper right", frameon=False, fontsize=11, labelcolor=INK)
lines = []
for lab, (w, h, c) in data.items():
    a, sa = wstats(w.age_gyr.values, w.wt.values)
    m0, sm0 = wstats(w.mu0.values, w.wt.values)
    e, se = wstats(w.extinction_ebv.values, w.wt.values)
    f, sf = wstats(w.FeH.values, w.wt.values)
    ml, sml = wstats(w.CMIXLA.values, w.wt.values)
    lines.append(f"{lab}: strict age {a:.2f} ± {sa:.2f}, μ0 {m0:.3f} ± {sm0:.3f}, E {e:.4f} ± {se:.4f}, [Fe/H] {f:.2f}, "
                 f"α_MLT {ml:.2f} ± {sml:.2f}; {w.simulation_id.nunique()} sets carry weight")
fig.suptitle("M30: W v1.4 in Ying's colours vs Ying's own isochrones — same data, same 1000 physics sets, same grid, same statistics",
             fontsize=13, color=INK, x=0.01, ha="left", y=0.995)
fig.text(0.01, 0.005, "\n".join(lines), fontsize=9, color=MUTED, va="bottom")
fig.subplots_adjust(left=0.04, right=0.99, top=0.90, bottom=0.14, hspace=0.38, wspace=0.18)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "m30_wvc_vs_yingiso_posteriors.png")
fig.savefig(out, dpi=140, facecolor="white")
print(out)
print("\n".join(lines))
