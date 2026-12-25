#!/usr/bin/env python3
"""q99_w8full.py restricted to the M30 test sets (2026-12-24; user: "how did this work on the 60 physics set?").
No new scoring: the 995-set re-scored cells of M30_W8 (q99_w8full/) cut to the sets of the earlier test. The earlier test
(q99_h.py) used the 50 sets every v8 fit kept and ages 10.0-16.8 every 0.4; here those same 50 sets and ages, so against
M30_W8S (W ext + v8, Ying's Z, V&C colours, Ying's box; q99/ cells) the one difference in Ying's box is the colours
(MIST here) and the null's cell (each fit's own bootstrap cell). Also all 60 sets, and all ages 8.0-17.0.
    q99_w8full_60.py   -> q99_w8full_60.txt, q99_w8full_60.png"""
import glob, importlib.util, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
spec = importlib.util.spec_from_file_location("w", f"{HERE}/q99_w8full.py"); W = importlib.util.module_from_spec(spec); spec.loader.exec_module(W)
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SETS60 = [int(r) for r in open(f"{LF}/M30_D4F.runs_ok").read().split()]
common = set(SETS60)                                   # = q99_h.py's 50 sets
for f in ("M30_W8B", "M30_W8H", "M30_W8E", "M30_W8S", "M30_H8S", "M30_D4F", "M30_yingiso"):
    common &= set(pd.read_csv(f"{LF}/{f}_refined/combined_2d_ks_results.csv", usecols=["simulation_id"]).simulation_id.unique())
TEST_AGES = np.round(np.arange(10.0, 16.81, 0.4), 1)
x = pd.concat([pd.read_csv(f) for f in glob.glob(f"{W.Q.OUT}/score_M30_W8_*.csv")], ignore_index=True)
nb = pd.concat([pd.read_csv(f) for f in glob.glob(f"{W.Q.OUT}/boot_M30_W8_*.csv")], ignore_index=True)
xs = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/q99/score_M30_W8S_*.csv")], ignore_index=True)
nbs = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/q99/boot_M30_W8S_*.csv")], ignore_index=True)
inbox = lambda d: d.distance_modulus.between(W.YBOX[0] - 1e-6, W.YBOX[1] + 1e-6)
testage = lambda d: np.isin(np.round(d.age_gyr, 1), TEST_AGES)
CASES = [  # label, cells, null, sets, region, ages
    ("M30_W8 (MIST), Ying's box, 50 sets, test ages", x[x.simulation_id.isin(common) & inbox(x) & testage(x)], nb),
    ("M30_W8S (V&C), Ying's box, 50 sets, test ages [earlier test]", xs[xs.simulation_id.isin(common)], nbs),
    ("M30_W8 (MIST), Ying's box, 60 sets, ages 8.0-17.0", x[x.simulation_id.isin(SETS60) & inbox(x)], nb),
    ("M30_W8 (MIST), whole grid, 50 sets, test ages", x[x.simulation_id.isin(common) & testage(x)], nb),
    ("M30_W8 (MIST), whole grid, 60 sets, ages 8.0-17.0", x[x.simulation_id.isin(SETS60)], nb),
    ("M30_W8 (MIST), whole grid, 995 sets, ages 8.0-17.0", x, nb),
]
out = [f"M30, the earlier test's sets (60 fine-mass DSEP4 sets; 50 kept by every fit) inside M30_W8 (W ext + v8, Ying's Z, MIST, 995 sets);"
       f" 5 best stored cells per (set, age); strict posterior (flat, cut mean + 3 sd), each fit's own null; Ying 2025 12.57 +- 0.54"]
R = {}
for lab, y0, null in CASES:
    out.append(f"== {lab}: {y0.simulation_id.nunique()} sets, {len(y0)} cells")
    for q in ("q95", "q99"):
        y = y0.rename(columns={q: "ks_statistic"})[W.Q.COLS]
        r = W.post(PL, y, null[q].values); R[(lab, q)] = r
        best = y.loc[y.ks_statistic.idxmin()]
        out.append(f"   {q}: {r['a']:5.2f} +- {r['sd']:.2f} Gyr, median {r['q50']:.2f} (16-84% {r['q16']:.2f}-{r['q84']:.2f}); weight >= 14.5 Gyr {r['old']:4.0%}; "
                   f"{r['nsets']:3d} sets carry weight; null {r['m0']:.4f} +- {r['s0']:.4f}; best cell {int(best.simulation_id)} {best.age_gyr:.1f} Gyr "
                   f"mu606 {best.distance_modulus:.2f} E {best.extinction_ebv:.3f} p {np.mean(null[q].values >= best.ks_statistic):.2f}")
INK = "#1a1a1a"; COL = {"q95": "#257de0", "q99": "#5b2a86"}
fig, axs = plt.subplots(1, 2, figsize=(16, 5.8), sharey=True)
for ax, labs, title in ((axs[0], [CASES[1][0], CASES[0][0]], "Ying's box, the earlier test's 50 sets and ages: V&C (dashed) vs MIST (solid)"),
                        (axs[1], [CASES[4][0]], "whole literature grid, the 60 sets, ages 8.0-17.0 (MIST)")):
    for lab in labs:
        for q in ("q95", "q99"):
            r = R[(lab, q)]
            if r["nsets"] == 0:
                ax.plot([], [], color=COL[q], lw=2.3, ls="--" if "V&C" in lab else "-", label=f"{lab.split(',')[0]}, {q[1:]}th: no set passes the cut")
                continue
            h, e = np.histogram(r["w"].age_gyr, bins=np.arange(7.9, 17.11, 0.4), weights=r["p"])
            ax.stairs(h / max(h.max(), 1e-12), e, color=COL[q], lw=2.3, ls="--" if "V&C" in lab else "-",
                      label=f"{lab.split(',')[0]}, {q[1:]}th: {r['a']:.1f} ± {r['sd']:.1f} Gyr, ≥ 14.5 Gyr {r['old']:.0%} ({r['nsets']} sets)")
    ax.axvspan(12.57 - 0.54, 12.57 + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
    ax.set_yticks([]); ax.set_ylim(0, 1.5); ax.set_xlabel("Age (Gyr)", color=INK); ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax.spines[["top", "right", "left"]].set_visible(False); ax.set_title(title, fontsize=10.5, color=INK, loc="left")
fig.suptitle("M30 test sets: strict posterior with the 95th (blue) vs the 99th (purple) percentile 2D KS, W ext + age head v8",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.02, right=0.99, top=0.87, bottom=0.1, wspace=0.05)
fig.savefig(f"{HERE}/q99_w8full_60.png", dpi=115, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/q99_w8full_60.txt", "w").write(txt + "\n"); print(txt)
