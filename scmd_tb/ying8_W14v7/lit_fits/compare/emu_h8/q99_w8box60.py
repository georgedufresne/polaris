#!/usr/bin/env python3
"""q99 on M30_W8 (MIST) for the 60 test sets with the cells chosen INSIDE Ying's box (2026-12-24). q99_w8full.py chose
the 5 best stored cells per (set, age) over the whole literature grid, so its "Ying's box" numbers only use those of them
that fall in the box (2108 of 4500 cells for the 50 test sets): not comparable with the earlier test (M30_W8S, V&C),
whose cells were the 5 best inside the box. Here: the 5 best stored cells per (set, age) inside Ying's box (mu606
14.6-14.9, E 0-0.10), all 60 sets, ages 8.0-17.0; the null = M30_W8's (q99_w8full/boot_*; same fit, same cell).
    q99_w8box60.py score TASK NTASKS | summary   -> q99_w8box60/score_*.csv, q99_w8box60.txt, q99_w8box60.png"""
import glob, importlib.util, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
spec = importlib.util.spec_from_file_location("w", f"{HERE}/q99_w8full.py"); W = importlib.util.module_from_spec(spec); spec.loader.exec_module(W)
SETS60 = [int(r) for r in open(f"{LF}/M30_D4F.runs_ok").read().split()]
W.Q.OUT = f"{HERE}/q99_w8box60"; os.makedirs(W.Q.OUT, exist_ok=True)
W.Q.CASES = {"M30": dict(W.Q.CASES["M30"], sets=SETS60, box=((14.6, 14.9), (0.0, 0.10)))}
TEST_AGES = np.round(np.arange(10.0, 16.81, 0.4), 1)


def summary():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
    import posterior_lit as PL
    common = set(SETS60)
    for f in ("M30_W8B", "M30_W8H", "M30_W8E", "M30_W8S", "M30_H8S", "M30_D4F", "M30_yingiso"):
        common &= set(pd.read_csv(f"{LF}/{f}_refined/combined_2d_ks_results.csv", usecols=["simulation_id"]).simulation_id.unique())
    x = pd.concat([pd.read_csv(f) for f in glob.glob(f"{W.Q.OUT}/score_M30_W8_*.csv")], ignore_index=True)
    nb = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/q99_w8full/boot_M30_W8_*.csv")], ignore_index=True)
    xs = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/q99/score_M30_W8S_*.csv")], ignore_index=True)
    nbs = pd.concat([pd.read_csv(f) for f in glob.glob(f"{HERE}/q99/boot_M30_W8S_*.csv")], ignore_index=True)
    ta = lambda d: np.isin(np.round(d.age_gyr, 1), TEST_AGES)
    cases = [("M30_W8S (V&C), 50 sets, test ages [earlier test]", xs[xs.simulation_id.isin(common)], nbs),
             ("M30_W8 (MIST), 50 sets, test ages", x[x.simulation_id.isin(common) & ta(x)], nb),
             ("M30_W8 (MIST), 60 sets, ages 8.0-17.0", x, nb)]
    out = [f"M30, Ying's box (mu606 14.6-14.9, E 0-0.10), cells = the 5 best stored per (set, age) INSIDE the box; strict posterior "
           f"(flat, cut mean + 3 sd), each fit's own null; max |q95 - stored| here {np.abs(x.q95 - x.ks_stored).max():.1e}"]
    INK = "#1a1a1a"; COL = {"q95": "#257de0", "q99": "#5b2a86"}
    fig, ax = plt.subplots(figsize=(11.5, 5.6))
    for lab, y0, null in cases:
        out.append(f"== {lab}: {y0.simulation_id.nunique()} sets, {len(y0)} cells")
        for q in ("q95", "q99"):
            y = y0.rename(columns={q: "ks_statistic"})[W.Q.COLS]
            r = W.post(PL, y, null[q].values); best = y.loc[y.ks_statistic.idxmin()]
            out.append(f"   {q}: {r['a']:5.2f} +- {r['sd']:.2f} Gyr, median {r['q50']:.2f} (16-84% {r['q16']:.2f}-{r['q84']:.2f}); weight >= 14.5 Gyr "
                       f"{r['old']:4.0%}; {r['nsets']:3d} sets carry weight; null {r['m0']:.4f} +- {r['s0']:.4f}; best cell {int(best.simulation_id)} "
                       f"{best.age_gyr:.1f} Gyr mu606 {best.distance_modulus:.2f} E {best.extinction_ebv:.3f} p {np.mean(null[q].values >= best.ks_statistic):.2f}")
            if "8.0-17.0" in lab or r["nsets"] == 0:
                continue
            h, e = np.histogram(r["w"].age_gyr, bins=np.arange(9.8, 17.21, 0.4), weights=r["p"])
            ax.stairs(h / max(h.max(), 1e-12), e, color=COL[q], lw=2.3, ls="--" if "V&C" in lab else "-",
                      label=f"{lab.split(',')[0]}, {q[1:]}th: {r['a']:.1f} ± {r['sd']:.1f} Gyr, ≥ 14.5 Gyr {r['old']:.0%} ({r['nsets']} sets)")
    ax.axvspan(12.57 - 0.54, 12.57 + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
    ax.set_yticks([]); ax.set_ylim(0, 1.5); ax.set_xlabel("Age (Gyr)", color=INK); ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_title(f"M30, {len(common)} test sets, Ying's box: W ext + v8 with V&C (dashed) vs MIST (solid) colours; 95th (blue) vs 99th (purple) KS",
                 fontsize=10.5, color=INK, loc="left")
    fig.tight_layout(); fig.savefig(f"{HERE}/q99_w8box60.png", dpi=120, facecolor="white")
    txt = "\n".join(out); open(f"{HERE}/q99_w8box60.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    else:
        W.Q.score("M30", "W8", int(sys.argv[2]), int(sys.argv[3]))
