#!/usr/bin/env python3
"""Age and distance table (PNG): our sCMD fits (strict posterior, mean +- sd) next to Ying et al. 2025 Table 7 (2D KS) and the
literature distance/reddening (lit_boxes), for the eight clusters of his paper plus NGC 6791. Every number is read from its
result file; NGC 6791 rows are fits of the DSEP 8.3 Gyr mock CMD (mock-recovery test), not of the real stars.
2026-12-11: added mu (apparent F606W modulus) and E for ours, Ying's and the literature, and the differences ours - Ying in
age and in the implied true modulus mu0 = mu - R E (R = A606/E68 = 2.68, lit_boxes/L0), with their significance.
    age_table.py   -> age_table.png (this folder)"""
import math
import os
import re

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
E = f"{B}/ying8_W14v7"
R = 2.68                     # A606 / E(F606W-F814W), lit_boxes/L0_conversions.json (F99, R_V 3.1)

# Ying et al. 2025 Table 7, 2D KS rows: age, mu (apparent F606W), E(F606W-F814W), each (value, error)
YING = {"M15": ((13.39, 0.39), (15.49, 0.03), (0.08, 0.01)), "M30": ((12.57, 0.54), (14.81, 0.06), (0.03, 0.01)),
        "M55": ((12.22, 0.56), (14.03, 0.05), (0.10, 0.01)), "NGC4147": ((12.48, 0.54), (16.48, 0.03), (0.01, 0.01)),
        "NGC5053": ((13.14, 0.54), (16.25, 0.04), (0.01, 0.01)), "NGC5466": ((11.82, 0.73), (16.14, 0.06), (0.02, 0.01)),
        "47Tuc": ((11.76, 0.76), (13.40, 0.05), (0.02, 0.01)), "NGC6362": ((11.61, 0.98), (14.69, 0.06), (0.06, 0.01))}


def post(grid, variant):
    """Our strict posterior: age, mu, E (mean, sd) from posterior_summary.csv and the implied mu0 from the weighted cells
    of posterior_weights.csv (reproduces the summary means exactly); None if not there yet."""
    f = f"{grid}/{variant}/posterior_summary.csv"
    if not os.path.exists(f):
        return None
    t = pd.read_csv(f).set_index("parameter")
    w = pd.read_csv(f"{grid}/{variant}/posterior_weights.csv",
                    usecols=["distance_modulus", "extinction_ebv", "P_KS_normalized"])
    p = w.P_KS_normalized / w.P_KS_normalized.sum()
    mu0 = w.distance_modulus - R * w.extinction_ebv
    m0 = float((p * mu0).sum())
    return {"age": (float(t.loc["age", "mean"]), float(t.loc["age", "std"])),
            "mu": (float(t.loc["dm", "mean"]), float(t.loc["dm", "std"])), "E": float(t.loc["ebv", "mean"]),
            "mu0": (m0, float(math.sqrt((p * (mu0 - m0) ** 2).sum())))}


def literature():
    """Isochrone-independent mu0 and E68 (lit_boxes/boxes.csv): mu606 = mu0 + R E68 with its sd."""
    b = pd.read_csv(f"{E}/lit_boxes/boxes.csv").drop_duplicates("cluster").set_index("cluster")
    return {c: {"mu": (r.mu606_center, math.hypot(r.mu0_sd, r.R * r.E68_sd)), "E": r.E68, "mu0": (r.mu0, r.mu0_sd)}
            for c, r in b.iterrows()}


def nsets(grid):
    f = f"{grid}/runs.txt"
    return sum(1 for _ in open(f)) if os.path.exists(f) else None


def ngc6791():
    """OG, New (DSEP3 physics on) and W v1.4 ([Fe/H] for our Z) from the six-way comparison (strict rule only)."""
    s = open("/dartfs-hpc/scratch/f007058/scmd_6way_comparison.txt").read()
    get = lambda lab: re.findall(r"([\d.]+) \+/- ([\d.]+)", re.search(rf"^{lab}\s+(.*)$", s, re.M).group(1))
    age, dm, eb = get(r"Age \(Gyr\)"), get(r"Dist\. Mod\."), get(r"E\(B-V\)")      # OG, New, Emul, W, W14, W14feh
    kept = dict(re.findall(r"^(\w+)\s+[\d,]+\s+(\d+)\s+[\d.]+\s", s, re.M))
    return {k: ([float(x) for x in age[i]], [float(x) for x in dm[i]], float(eb[i][0]), kept[k])
            for k, i in (("OG", 0), ("New", 1), ("W14feh", 5))}


# (cluster, key, [Fe/H] prior, model label, grid dir, strict variant)
ROWS = [
    ("M15 (NGC 7078)", "M15", "-2.27", "DSEP4, Monte Carlo on", f"{B}/m15_final_mc_refined", "posterior_strict_yingbox"),
    ("", "M15", "", "W v1.4", f"{B}/m15_final_W14v7_1000_refined", "posterior_strict_yingbox"),
    ("M30 (NGC 7099)", "M30", "-2.31", "W v1.4", f"{E}/fits/M30_refined", "posterior_strict"),
    ("M55 (NGC 6809)", "M55", "-1.90", "W v1.4", f"{E}/fits/M55_refined", "posterior_strict"),
    ("NGC 4147", "NGC4147", "-1.82", "W v1.4", f"{E}/fits/NGC4147_refined", "posterior_strict"),
    ("", "NGC4147", "", "Ying's isochrones, our pipeline", f"{E}/fits/NGC4147_yingiso_refined", "posterior_strict"),
    ("NGC 5053", "NGC5053", "-2.25", "W v1.4", f"{E}/fits/NGC5053_refined", "posterior_strict"),
    ("NGC 5466", "NGC5466", "-2.00", "W v1.4", f"{E}/fits/NGC5466_refined", "posterior_strict"),
    ("47 Tuc (NGC 104)", "47Tuc", "-0.77", "DSEP4, Monte Carlo on", f"{B}/tuc_final_mc_refined", "posterior_strict_D17"),
    ("", "47Tuc", "", "W v1.4", f"{B}/tuc_final_W14v7_refined", "posterior_strict_D17"),
    ("NGC 6362", "NGC6362", "-1.08", "W v1.4", f"{E}/fits/NGC6362_refined", "posterior_strict"),
]

INK, MUTED, RULE, BAND = "#1a1a1a", "#5f5e5a", "#d9d8d4", "#f4f3f0"
ORANGE, RED = "#c26a00", "#c0392b"


def colour(z):
    return INK if z is None or z < 1 else (ORANGE if z < 2 else RED)


def pm(v, s, nd=2):
    return f"{v:.{nd}f} ± {s:.{nd}f}"


def delta(d, s):
    return f"{d:+.2f} ({abs(d) / s:.1f}σ)", abs(d) / s


LIT = literature()
table = []          # rows of (text, colour) per column
for cl, key, feh, model, g, sv in ROWS:
    n, r = nsets(g), post(g, sv)
    ya, ym, ye = YING[key]
    lit = LIT[key]
    first = bool(cl)
    y_mu0 = (ym[0] - R * ye[0], math.hypot(ym[1], R * ye[1]))
    row = [(cl, INK), (feh, INK), (model + (f"  ({n})" if n else ""), MUTED)]
    if r is None:
        row += [("running", MUTED)] + [("", INK)] * 6
    else:
        z_our = abs(r["mu0"][0] - lit["mu0"][0]) / math.hypot(r["mu0"][1], lit["mu0"][1])
        dag = " †" if key in ("M15", "NGC5053", "47Tuc", "NGC6362") else ""          # Ying rows not reproducible from his files
        row += [(pm(*r["age"]), INK), (pm(*ya) + dag if first else "", INK),
                (f"{pm(*r['mu'])} ({r['E']:.3f})", colour(z_our))]
        if first:
            z_y = abs(y_mu0[0] - lit["mu0"][0]) / math.hypot(y_mu0[1], lit["mu0"][1])
            row += [(f"{pm(*ym)} ({ye[0]:.2f})", colour(z_y)), (f"{pm(*lit['mu'])} ({lit['E']:.3f})", MUTED)]
        else:
            row += [("", INK), ("", INK)]
        da, za = delta(r["age"][0] - ya[0], math.hypot(r["age"][1], ya[1]))
        dm, zm = delta(r["mu0"][0] - y_mu0[0], math.hypot(r["mu0"][1], y_mu0[1]))
        row += [(da, colour(za)), (dm, colour(zm))]
    table.append(row)
for i, (lab, key) in enumerate((("OG isochrones", "OG"), ("DSEP3 (dsepX_fixed), physics on", "New"),
                                ("W v1.4", "W14feh"))):
    (am, asd), (dmm, dms), eb, k = ngc6791()[key]
    # these fits are of the DSEP mock CMD (input 8.3 Gyr, DM 13.28, E(B-V) 0.20; Dufresne+2026 mock-recovery test), which
    # every NGC 6791 pipeline reads as its "observed" file -- not of the real Gaia stars
    da, za = delta(am - 8.3, asd)
    dmu, zm = delta(dmm - 13.28, dms)
    table.append([("NGC 6791 mock" if i == 0 else "", INK), ("+0.30" if i == 0 else "", INK), (f"{lab}  ({k})", MUTED),
                  (pm(am, asd), INK), ("input 8.3" if i == 0 else "", MUTED), (f"{pm(dmm, dms)} ({eb:.3f})", INK),
                  ("", INK), ("input 13.28 (0.20)" if i == 0 else "", MUTED), (da, colour(za)), (dmu, colour(zm))])

cols = ["Cluster", "[Fe/H]", "Isochrones (sets)", "Our age", "Ying 2025 age", "Our μ (E)", "Ying 2025 μ (E)",
        "Literature μ (E)", "Δ age", "Δ μ₀"]
xs = [0.006, 0.112, 0.153, 0.336, 0.416, 0.498, 0.627, 0.734, 0.846, 0.925]
NOTES = [
    "μ = apparent F606W distance modulus, E = E(F606W−F814W): the same convention in our fits and Ying's code (NGC 6791: apparent G modulus, E(B−V)). "
    "Literature = isochrone-independent distances and reddenings",
    "(lit_boxes/BOXES.md: μ = μ₀ + 2.68 E). Our ± = strict posterior sd, which is not a calibrated uncertainty (lit_fits/STATS.md).",
    "Δ = ours − Ying (NGC 6791: − the mock's input). Δμ₀ compares the implied true moduli μ − 2.68 E, so reddening differences cancel; "
    "σ = both uncertainties in quadrature.",
    "Colours: orange 1–2σ, red > 2σ. The μ cells are coloured by their μ₀ offset from the literature μ₀.",
    "† Ying's reference rows: NGC 5053's comes from his fiducial-line fit (his 2D-KS file gives 11.93 ± 0.53, μ 16.34); M15, 47 Tuc and NGC 6362 "
    "cannot be reproduced from his files;",
    "his M55 age is held young by his E ≥ 0.08 floor (open box: 14.1 ± 1.6). Our M30, M55 and M15 (W) fits sit at the age ceiling / box corner "
    "(audit F01, F06). NGC 6791 rows fit the 8.3 Gyr DSEP mock.",
]

nrow = len(table)
fig_h = 0.42 * (nrow + 2) + 0.30 * len(NOTES) + 0.5
fig, ax = plt.subplots(figsize=(19, fig_h))
ax.set_axis_off()
ax.set_xlim(0, 1)
y0 = nrow + 1.2
ax.text(0.006, nrow + 1.85, "Absolute ages and distance moduli (Gyr, mag): our sCMD fits vs Ying et al. 2025 and the literature",
        fontsize=14, weight="bold", color=INK, va="center")
for x, c in zip(xs, cols):
    ax.text(x, y0, c, fontsize=10.5, weight="bold", color=INK, va="center")
ax.plot([0.003, 0.997], [y0 - 0.45] * 2, color=INK, lw=1)
group = -1
for i, r in enumerate(table):
    y = y0 - 1 - i
    if r[0][0]:
        group += 1
        if i:
            ax.plot([0.003, 0.997], [y + 0.5] * 2, color=RULE, lw=0.8)
    if group % 2 == 1:
        ax.add_patch(plt.Rectangle((0.003, y - 0.5), 0.994, 1.0, color=BAND, zorder=0, lw=0))
    for j, (x, (v, c)) in enumerate(zip(xs, r)):
        ax.text(x, y, v, fontsize=10, color=c, va="center", weight="bold" if (j == 0 or c in (ORANGE, RED)) else "normal")
ax.plot([0.003, 0.997], [y0 - 0.5 - nrow] * 2, color=INK, lw=1)
for k, t in enumerate(NOTES):
    ax.text(0.006, y0 - 1.05 - nrow - 0.62 * k, t, fontsize=8.6, color=MUTED, va="center")
fig.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
ax.set_ylim(y0 - 0.9 - nrow - 0.62 * len(NOTES), nrow + 2.2)
out = f"{E}/age_table.png"
fig.savefig(out, dpi=150, facecolor="white")
print(out)
for r in table:
    print(" | ".join(v for v, _ in r))
