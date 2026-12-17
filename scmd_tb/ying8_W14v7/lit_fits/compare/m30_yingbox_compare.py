#!/usr/bin/env python3
"""M30 in Ying's own box, on the sets both fits share: W v1.4 in Ying's colours (M30_WVC_refined) vs Ying's own
isochrones (M30_yingiso_refined).

Box = Ying et al. 2025 Table 4 for M30: mu 14.6-14.9 (apparent F606W modulus, as his code and ours define mu),
E(V-I) 0.00-0.10 applied as the F606W-F814W shift (his code's convention = our reddening "evi"); the same numbers are the
"oldbox" variant of posterior_lit.py. [Fe/H] N(-2.31, 0.10) and [alpha/Fe] N(0.40, 0.1) are not grid axes: they are the
inputs of his Zenodo physics sets, which both fits use (here only the 972 sets present in both).
Rule = the strict rule of posterior_lit.py (KS <= null mean + 3 sd of each fit's own bootstrap null, lowest-KS cell per
(run, age), null-KDE weights; posterior_lit.variant(mode="flat")), run here on the shared sets inside the box.
Also: per-set best age in the box for each model (paired), and where the weighted sets sit in W's training domain
(diffusion floor 0.6) and in Ying's cocoef branch (>= 1).
    m30_yingbox_compare.py -> m30_yingbox_compare.png, m30_yingbox_compare.txt (this folder)"""
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
sys.path.insert(0, L)
import posterior_lit as PL  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BOX = ((14.6, 14.9), (0.0, 0.10))
VAR = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}"
FITS = {"W v1.4 in Ying's colours": ("M30_WVC_refined", "#257de0"), "Ying's own isochrones": ("M30_yingiso_refined", "#f47230")}
YING = dict(age=(12.57, 0.54), mu=14.81, E=0.03)
INK, MUTED, BAND = "#1a1a1a", "#5f5e5a", "#d9d8d4"
R = PL.R


def load(fit, shared):
    G = f"{L}/fits/{fit}"
    lim = {int(k): v for k, v in pd.read_json(f"{G}/age_limits.json", typ="series").items()}
    raw = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
    rows = raw[raw.age_gyr < raw.simulation_id.map(lim) - 1e-6]
    rows = rows[rows.simulation_id.isin(shared)]
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    m0, s0 = float(boot.mean()), float(boot.std())
    inb = ((rows.distance_modulus >= BOX[0][0] - 1e-6) & (rows.distance_modulus <= BOX[0][1] + 1e-6)
           & (rows.extinction_ebv >= BOX[1][0] - 1e-6) & (rows.extinction_ebv <= BOX[1][1] + 1e-6))
    rows = rows[inb.values]
    w = PL.variant(rows, PL.Kernel(boot), m0, s0, None, mode="flat")
    best = rows.sort_values(["simulation_id", "ks_statistic"]).drop_duplicates("simulation_id")
    best = best.assign(z=(best.ks_statistic - m0) / s0)
    return w, best, (m0, s0)


def ws(x, w):
    m = np.sum(w * x) / np.sum(w)
    return m, np.sqrt(np.sum(w * (x - m) ** 2) / np.sum(w))


shared = sorted(set(int(x) for x in open(f"{L}/fits/M30_WVC_refined/runs.txt").read().split())
                & set(int(x) for x in open(f"{L}/fits/M30_yingiso_refined/runs.txt").read().split()))
mc = PL.P.read_mc_inputs(VAR, shared).set_index("simulation_id")
res, out = {}, []
out.append(f"M30, Ying's box mu {BOX[0]}, E {BOX[1]}; {len(shared)} shared sets; strict rule (posterior_lit flat)")
out.append(f"all shared sets: [Fe/H] {mc.FeH.mean():.3f} +- {mc.FeH.std():.3f}, [a/Fe] {mc.alphafe.mean():.3f} +- "
           f"{mc.alphafe.std():.3f} (Ying's prior N(-2.31, 0.10), N(0.40, 0.1)); cocoef >= 1: {(mc.cocoef >= 1).mean():.3f}; "
           f"FGRY or FGRZ < 0.6 (below W's training floor): {((mc.FGRY < 0.6) | (mc.FGRZ < 0.6)).mean():.3f}")
for lab, (fit, col) in FITS.items():
    w, best, (m0, s0) = load(fit, shared)
    w = w.join(mc[["FeH", "alphafe", "CMIXLA", "cocoef", "FGRY", "FGRZ"]], on="simulation_id")
    w["mu0"] = w.distance_modulus - R * w.extinction_ebv
    p = w.P_KS_normalized.values
    res[lab] = (w, best, col)
    a, sa = ws(w.age_gyr.values, p)
    m, sm = ws(w.mu0.values, p)
    e, se = ws(w.extinction_ebv.values, p)
    out.append(f"\n{lab} ({fit}): null {m0:.5f} +- {s0:.5f}; {w.simulation_id.nunique()} sets carry weight, "
               f"{len(w)} (run, age) rows")
    out.append(f"  age {a:.2f} +- {sa:.2f}; apparent mu {ws(w.distance_modulus.values, p)[0]:.3f}; mu0 {m:.3f} +- {sm:.3f}; "
               f"E {e:.4f} +- {se:.4f}")
    out.append(f"  weighted [Fe/H] {ws(w.FeH.values, p)[0]:.3f}, [a/Fe] {ws(w.alphafe.values, p)[0]:.3f}, "
               f"alpha_MLT {ws(w.CMIXLA.values, p)[0]:.2f}; weight in cocoef >= 1 sets {p[w.cocoef.values >= 1].sum():.3f}; "
               f"weight in sets below W's diffusion floor {p[((w.FGRY < 0.6) | (w.FGRZ < 0.6)).values].sum():.3f}")
    out.append(f"  per-set best cell in the box: z <= 3 for {(best.z <= 3).sum()} of {len(best)} sets; "
               f"best z {best.z.min():+.2f}")
bw, by = res["W v1.4 in Ying's colours"][1], res["Ying's own isochrones"][1]
pair = bw.merge(by, on="simulation_id", suffixes=("_w", "_y"))
both = pair[(pair.z_w <= 3) & (pair.z_y <= 3)]
d = both.age_gyr_w - both.age_gyr_y
out.append(f"\npaired per-set best age (both z <= 3, {len(both)} sets): W - Ying median {d.median():+.2f} Gyr "
           f"(16-84 % {d.quantile(.16):+.2f} .. {d.quantile(.84):+.2f}); W older in {(d > 0).mean():.2f} of them")
out.append(f"same sets, all {len(pair)}: W - Ying median {(pair.age_gyr_w - pair.age_gyr_y).median():+.2f} Gyr; "
           f"cocoef >= 1 sets {(pair.age_gyr_w - pair.age_gyr_y)[mc.loc[pair.simulation_id].cocoef.values >= 1].median():+.2f}, "
           f"cocoef < 1 {(pair.age_gyr_w - pair.age_gyr_y)[mc.loc[pair.simulation_id].cocoef.values < 1].median():+.2f}")
txt = "\n".join(out)
print(txt)
open(f"{HERE}/m30_yingbox_compare.txt", "w").write(txt + "\n")

fig, axs = plt.subplots(1, 4, figsize=(18, 4.9))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
for k, (col, xl, bins) in enumerate([("age_gyr", "Age (Gyr)", np.arange(7.95, 17.16, 0.2)),
                                    ("mu0", "Implied true modulus  μ − 2.68 E", np.arange(14.30, 14.95, 0.015)),
                                    ("extinction_ebv", "E(F606W − F814W)", np.arange(-0.0025, 0.1026, 0.005))]):
    ax = axs[k]
    for lab, (w, best, c) in res.items():
        y, e = np.histogram(w[col], bins=bins, weights=w.P_KS_normalized)
        ax.stairs(y / y.sum(), e, color=c, lw=2, label=lab)
    ax.set_yticks([])
    ax.set_xlabel(xl, color=INK, fontsize=10)
    if col == "age_gyr":
        ax.axvspan(YING["age"][0] - YING["age"][1], YING["age"][0] + YING["age"][1], color=BAND, alpha=0.6, lw=0, zorder=0)
        ax.set_title("Age (band = Ying 2025 Table 7)", fontsize=10, color=INK, loc="left")
    elif col == "mu0":
        ax.axvline(YING["mu"] - R * YING["E"], color=INK, lw=1, ls=":")
        ax.set_title("Distance (dotted = Ying Table 7)", fontsize=10, color=INK, loc="left")
    else:
        ax.axvline(YING["E"], color=INK, lw=1, ls=":")
        ax.set_title("Reddening (dotted = Ying Table 7)", fontsize=10, color=INK, loc="left")
ax = axs[3]
ok = (pair.z_w <= 3) & (pair.z_y <= 3)
ax.scatter(pair.age_gyr_y[~ok], pair.age_gyr_w[~ok], s=10, color="#b4b2a9", lw=0, label="either fails (z > 3)")
ax.scatter(pair.age_gyr_y[ok], pair.age_gyr_w[ok], s=16, color=INK, lw=0, label="both pass")
ax.plot([8, 17], [8, 17], color=MUTED, lw=1, ls="--")
ax.set_xlabel("Best age with Ying's isochrones (Gyr)", color=INK, fontsize=10)
ax.set_ylabel("Best age with W, Ying's colours (Gyr)", color=INK, fontsize=10)
ax.set_title("Same set, best cell in the box", fontsize=10, color=INK, loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower right")
h, lb = axs[0].get_legend_handles_labels()
fig.legend(h, lb, loc="upper right", frameon=False, fontsize=10)
fig.suptitle(f"M30 in Ying's box (μ 14.6–14.9, E 0–0.10), the {len(shared)} physics sets both fits share, strict rule",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.03, right=0.99, top=0.83, bottom=0.13, wspace=0.22)
fig.savefig(f"{HERE}/m30_yingbox_compare.png", dpi=130, facecolor="white")
