"""NGC5053_VCBOX99 posterior against Martin Ying's own NGC 5053 2D-KS posterior, both weighting rules on the same axes.

2026-12-27. Four things on one set of axes (age, distance modulus, reddening, [Fe/H]):
- NGC5053_VCBOX99 strict posterior (blue bars): our W ext + age head v8 isochrones in his recipe (his Z, V&C colours,
  binary 0.073 Milone+12, PDMF -1.26 Ebrahimi+20), his box (mu606 16.1-16.4, E 0-0.03), his ages 8-16, 1000 sets,
  2D KS at the 99th percentile. Weight = bootstrap-null density, cut at null mean + 3 sd (our rule).
- The same fit with his weighting rule (dark blue step): Gaussian in KS - KS_min. His rule's width s = 0.003 is 0.20 x his
  best KS (0.01489); our KS values run about 2x his, so the same relative width, 0.20 x our best, is used.
- His own 2D-KS results (aqua step): Catherine/NGC5053/utiles/NGC5053_chi2_2dKS.csv (one gp_minimize cell per set and
  age, 9765 sets), chi2 < 1, Gaussian rule s = 0.003 (the rule that reproduces his M30, M55, NGC 4147 and NGC 5466 rows;
  audit C14/C20). [Fe/H] per set from his Zenodo var table (zenodo/NGC5053/NGC5053_MC_iso.h5). Gives 11.93 +- 0.53.
- Ying 2025 Table 7 NGC 5053 "2D K-S" row (dashed): 13.14 +- 0.54 etc., drawn as a Gaussian from mean +- sd. The audit
  (C14) showed this row is his fiducial-line fit file, not his 2D-KS fit.
Output: ngc5053_vcbox99_posterior.png here, and the numbers in ngc5053_vcbox99_posterior.txt.
"""
import os
import h5py
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIT = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits", "NGC5053_VCBOX99_refined")
HIS = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/NGC5053/utiles/NGC5053_chi2_2dKS.csv"
H5 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/NGC5053/NGC5053_MC_iso.h5"
INK, MUTED, RULE = "#1a1a1a", "#5f5e5a", "#d9d8d4"
BLUE, BLUE_DK, AQUA = "#257de0", "#0f4a96", "#00b894"   # palette slot 1, its 650 step (same fit), slot 3 (his isochrones)
HIS_S, HIS_BEST = 0.003, None                           # his Gaussian width; his best KS is read from the file
YING = {"age": (13.14, 0.54), "dm": (16.25, 0.04), "ebv": (0.01, 0.01), "feh": (-2.31, 0.11)}   # Table 7, 2D K-S row
BOX = {"age": (8.0, 16.0), "dm": (16.10, 16.40), "ebv": (0.0, 0.03)}                         # global_var.py define_range
EDGES = {"age": np.arange(7.9, 16.11, 0.2), "dm": np.arange(16.095, 16.4151, 0.01),
         "ebv": np.arange(-0.001, 0.0331, 0.002), "feh": np.arange(-2.70, -1.779, 0.04)}
PANELS = [("age", "Age (Gyr)", (9.6, 16.6)), ("dm", r"Distance modulus $\mu_{606}$", (16.06, 16.46)),
          ("ebv", "E(F606W$-$F814W)", (-0.002, 0.042)), ("feh", "[Fe/H]", (-2.70, -1.80))]
FMT = {"age": ".2f", "dm": ".2f", "ebv": ".3f", "feh": ".2f"}

# ours: strict posterior rows (lowest-KS cell per set and age, KS <= null mean + 3 sd)
w = pd.read_csv(f"{FIT}/posterior_strict/posterior_weights.csv")
ours = pd.DataFrame({"age": w.age_gyr, "dm": w.distance_modulus, "ebv": w.extinction_ebv, "feh": w.FeH, "ks": w.ks_statistic})

# his: one cell per set and age, [Fe/H] from the Zenodo var table
d = pd.read_csv(HIS)
d = d[d.chi2 < 1].copy()
with h5py.File(H5, "r") as h:
    feh = {r: h[f"{r}/var/block0_values"][0][0] for r in d.mc_num.unique() if f"{r}" in h}
his = pd.DataFrame({"age": d.age / 1000, "dm": d.dm, "ebv": d.red, "feh": d.mc_num.map(feh), "ks": d.chi2})
HIS_BEST = his.ks.min()
rel = HIS_S / HIS_BEST

SERIES = [  # name, frame, weights, colour, kind, label
    ("ours", ours, w.P_KS_normalized.to_numpy(), BLUE, "bars",
     f"Ours: W8 isochrones in his recipe and box, KS 99th, our weighting (bootstrap noise): "
     f"{w.simulation_id.nunique()} of 1000 sets pass"),
    ("ours_his", ours, np.exp(-0.5 * ((ours.ks - ours.ks.min()) / (rel * ours.ks.min())) ** 2), BLUE_DK, "step",
     f"Ours, same fit, his weighting rule (Gaussian in KS $-$ KS$_{{min}}$, width {rel:.2f} $\\times$ best KS, as his)"),
    ("his", his, np.exp(-0.5 * ((his.ks - HIS_BEST) / HIS_S) ** 2), AQUA, "step",
     f"His own 2D-KS results file ({his.ks.size:,} cells, {d.mc_num.nunique():,} sets), his weighting rule"),
]


def stats(f, wt, par):
    ok = np.isfinite(f[par].to_numpy())
    x, q = f[par].to_numpy()[ok], wt[ok] / wt[ok].sum()
    m = (q * x).sum()
    return m, np.sqrt((q * (x - m) ** 2).sum())


lines = []
fig, axes = plt.subplots(1, 4, figsize=(17, 5.0), gridspec_kw=dict(width_ratios=[1.45, 1, 1, 1]))
H = {}
for ax, (par, xlabel, xlim) in zip(axes, PANELS):
    top, arts, labs = 0, [], []
    for name, f, wt, col, kind, _ in SERIES:
        ok = np.isfinite(f[par].to_numpy())
        p, e = np.histogram(f[par].to_numpy()[ok], bins=EDGES[par], weights=wt[ok])
        dens = p / p.sum() / np.diff(e)
        c = 0.5 * (e[1:] + e[:-1])
        if kind == "bars":
            art = ax.bar(c, dens, width=np.diff(e) * 0.82, color=col, alpha=0.9, linewidth=0, zorder=2)
        else:
            art = ax.stairs(dens, e, color=col, linewidth=2, zorder=3)
        m, sd = stats(f, wt, par)
        H.setdefault(name, art); arts.append(art); labs.append(f"{m:{FMT[par]}} $\\pm$ {sd:{FMT[par]}}")
        lines.append(f"{name:9s} {par:4s} {m:8.3f} +- {sd:.3f}")
        top = max(top, dens.max())
    m, sd = YING[par]
    x = np.linspace(*xlim, 600)
    g = np.exp(-0.5 * ((x - m) / sd) ** 2) / (sd * np.sqrt(2 * np.pi))
    art, = ax.plot(x, g, color=INK, linewidth=1.4, linestyle=(0, (5, 2.5)), zorder=4)
    H.setdefault("ying", art); arts.append(art); labs.append(f"{m:g} $\\pm$ {sd:g}")
    top = max(top, g.max())
    lo, hi = BOX[par] if par in BOX else (None, None)
    if par == "age":
        ax.axvspan(hi, xlim[1], color=RULE, alpha=0.5, linewidth=0, zorder=0)
        ax.text(hi + 0.06, top * 0.98, "beyond his\nisochrones", color=MUTED, fontsize=8.5, va="top")
    elif lo is not None:
        for xb in (lo, hi):
            if xlim[0] < xb < xlim[1]:
                ax.axvline(xb, ymax=0.70, color=MUTED, linewidth=1, linestyle=(0, (2, 3)), zorder=1)
        ax.text(hi + (xlim[1] - xlim[0]) * 0.03, 0.70, "his box\nedge", color=MUTED, fontsize=8.5, va="top",
                transform=ax.get_xaxis_transform())
    ax.legend(arts, labs, loc="upper left", frameon=False, fontsize=8.5, labelcolor=INK, handlelength=1.6,
              bbox_to_anchor=(0.0, 1.0), borderaxespad=0)
    ax.set_xlim(*xlim); ax.set_ylim(0, top * 1.55); ax.set_yticks([])
    ax.set_xlabel(xlabel, color=INK)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.spines[["top", "right", "left"]].set_visible(False); ax.spines["bottom"].set_color(MUTED)

axes[0].set_ylabel("posterior density", color=INK)
fig.legend([H[n] for n, *_ in SERIES] + [H["ying"]], [s[-1] for s in SERIES] +
           ["Ying 2025 Table 7 \"2D K-S\" row, drawn as a Gaussian from his mean $\\pm$ sd; the audit found this row is "
            "his fiducial-line fit, not his 2D-KS fit"],
           loc="upper left", ncol=1, frameon=False, fontsize=9.5, bbox_to_anchor=(0.005, 0.95), labelcolor=INK)
a0, a1, a2 = (stats(f, wt, "age") for _, f, wt, *_ in SERIES)
fig.suptitle(f"NGC 5053 age: ours {a0[0]:.2f} $\\pm$ {a0[1]:.2f} Gyr ({a1[0]:.2f} $\\pm$ {a1[1]:.2f} with his weighting), "
             f"his own 2D-KS results {a2[0]:.2f} $\\pm$ {a2[1]:.2f}", x=0.01, ha="left", y=0.995, fontsize=12, color=INK)
fig.text(0.01, 0.015, "Each curve: lowest-KS cell per (set, age), flat over sets. Our weighting: bootstrap-null density, "
         "cut at null mean + 3 sd. His weighting: Gaussian in KS above the best fit, width set relative to the best fit. "
         "Dotted lines: his box.", fontsize=8.5, color=MUTED)
fig.subplots_adjust(left=0.025, right=0.99, top=0.70, bottom=0.16, wspace=0.07)
out = os.path.join(HERE, "ngc5053_vcbox99_posterior.png")
fig.savefig(out, dpi=130, facecolor="white"); print(out)
with open(os.path.join(HERE, "ngc5053_vcbox99_posterior.txt"), "w") as fh:
    fh.write(f"his best KS {HIS_BEST:.5f}, his s {HIS_S} = {rel:.3f} x best; our best KS {ours.ks.min():.5f}, "
             f"our s {rel * ours.ks.min():.5f}\n" + "\n".join(lines) + "\n")
print(open(os.path.join(HERE, "ngc5053_vcbox99_posterior.txt")).read())
