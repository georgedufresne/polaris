#!/usr/bin/env python3
"""The 95th vs the 99th percentile 2D KS on the full M30_W8 fit (2026-12-23; user: "can you do M30_W8 995 of 1,000 this
again but use 99? Do it after the posterior is done from the bootstrap").
M30_W8 = W ext + age head v8, Ying's Z, MIST colours, the literature grid (mu606 14.26-15.19, E 0-0.10), 995 sets.
Method = ../why_old/q99_test.py and q99_h.py (score/boot used as they are; one change, the percentile):
  score  for each set and age, the K = 5 stored cells with the lowest stored KS are re-scored with the frozen code,
         keeping the 95th (must reproduce the stored KS), 97th, 99th percentiles and the max of |ECDF diff|.
         Differences from the 50-set test, both forced by this fit: all 995 sets; all 91 ages 8.0-17.0 (the test's
         10.0-16.8 every 0.4 would miss the 16.9-17.0 cells where this fit's best cells sit); no box (the whole grid).
  boot   1000 draws of the bootstrap null at the fit's own bootstrap cell (bootstrap_summary.json; fresh reference, AST
         resampling, as production), keeping q95 (must reproduce the production null's first 1000 values) and q99.
  summary  strict posterior (posterior_lit.variant, mode "flat", cut = mean + 3 sd of the null) with q95 and with q99 on
         the same cells, each with its own null; also restricted to Ying's box (mu606 14.6-14.9) for comparison with
         M30_W8S; per-set best-cell ages; -> q99_w8full.txt, q99_w8full.png
    q99_w8full.py score TASK NTASKS | boot TASK NTASKS | summary"""
import glob, importlib.util, json, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
WO = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/why_old"
spec = importlib.util.spec_from_file_location("q99_test", f"{WO}/q99_test.py"); Q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(Q)
D = f"{LF}/M30_W8_refined"
SETS = [int(r) for r in open(f"{D}/runs.txt").read().split()]
Q.OUT = f"{HERE}/q99_w8full"; os.makedirs(Q.OUT, exist_ok=True)
Q.AGES = np.round(np.arange(8.0, 17.01, 0.1), 1)
Q.CASES = {"M30": dict(Q.CASES["M30"], sets=SETS, box=((14.0, 15.5), (0.0, 0.2)), models={"W8": (D, f"{D}/age_limits.json")})}
YBOX = (14.6, 14.9)


def boot(task, ntask):
    b = json.load(open(f"{D}/bootstrap_summary.json"))
    S = Q.setup(D, 99.0); ctx = Q.context(S)
    ids = list(range(Q.NBOOT))[task::ntask]
    f = f"{Q.OUT}/boot_M30_W8_{task}.csv"
    if os.path.exists(f):
        ids = sorted(set(ids) - set(pd.read_csv(f).bootstrap_number))
    for i in ids:
        r = Q.B.realisations(ctx, int(b["simulation_id"]), float(b["age_gyr"]), float(b["distance_modulus"]), float(b["extinction_ebv"]),
                             [i], resample_ast=bool(b.get("resample_ast", True)), fresh_reference=bool(b.get("fresh_reference", True)))[0]
        pd.DataFrame([dict(bootstrap_number=i, q99=r["ks_statistic"], q95=r["p95_diff"])]).to_csv(f, mode="a", header=not os.path.exists(f), index=False)


def post(PL, y, null):
    m0, s0 = null.mean(), null.std()
    w = PL.variant(y, PL.Kernel(null), m0, s0, None, mode="flat")
    if w.empty:                                           # nothing passes the cut (2026-12-24: a 50-set q99 case)
        return dict(w=w, p=np.array([]), a=np.nan, sd=np.nan, q16=np.nan, q50=np.nan, q84=np.nan, old=np.nan, top=np.nan,
                    nsets=0, m0=m0, s0=s0)
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); age = w.age_gyr.values
    a = float(np.sum(p * age)); sd = float(np.sqrt(np.sum(p * (age - a) ** 2)))
    o = np.argsort(age); c = np.cumsum(p[o]); q16, q50, q84 = (float(age[o][np.searchsorted(c, q)]) for q in (0.16, 0.5, 0.84))
    return dict(w=w, p=p, a=a, sd=sd, q16=q16, q50=q50, q84=q84, old=float(p[age >= 14.5].sum()), top=float(p[age >= 16.5].sum()),
                nsets=w.simulation_id.nunique(), m0=m0, s0=s0)


def summary():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
    import posterior_lit as PL
    INK, MUTED = "#1a1a1a", "#5f5e5a"; COL = {"q95": "#257de0", "q99": "#5b2a86"}
    x = pd.concat([pd.read_csv(f) for f in glob.glob(f"{Q.OUT}/score_M30_W8_*.csv")], ignore_index=True)
    nb = pd.concat([pd.read_csv(f) for f in glob.glob(f"{Q.OUT}/boot_M30_W8_*.csv")], ignore_index=True).sort_values("bootstrap_number")
    prod = pd.read_csv(f"{D}/bootstrap_2d_ks_results.csv").set_index("bootstrap_number").ks_statistic.reindex(nb.bootstrap_number).values
    b = json.load(open(f"{D}/bootstrap_summary.json"))
    out = [f"M30_W8 (W ext + age head v8, Ying's Z, MIST, literature grid): {x.simulation_id.nunique()} sets, "
           f"{x.groupby(['simulation_id', 'age_gyr']).ngroups} (set, age) pairs, {len(x)} cells re-scored ({Q.K} best stored per set and age, ages 8.0-17.0)",
           f"  checks: max |q95 - stored KS| {np.abs(x.q95 - x.ks_stored).max():.1e}; {len(nb)} null draws at cell "
           f"{b['simulation_id']} {b['age_gyr']} Gyr mu606 {b['distance_modulus']} E {b['extinction_ebv']}, max |q95 - production null| {np.nanmax(np.abs(nb.q95.values - prod)):.1e}"]
    ps = glob.glob(f"{D}/posterior_strict/posterior_summary.csv")
    if ps:
        out.append("  production strict posterior (all cells, q95, production null): " + pd.read_csv(ps[0]).to_string(index=False).replace("\n", "\n    "))
    fig, axs = plt.subplots(1, 2, figsize=(16, 5.8), sharey=True)
    for k, (lab, sel) in enumerate((("whole literature grid", np.ones(len(x), bool)),
                                     (f"Ying's box only (mu606 {YBOX[0]}-{YBOX[1]})", x.distance_modulus.between(YBOX[0] - 1e-6, YBOX[1] + 1e-6).values))):
        out.append(f"===== {lab}")
        ax = axs[k]
        for q in ("q95", "q99"):
            y = x[sel].rename(columns={q: "ks_statistic"})[Q.COLS]
            r = post(PL, y, nb[q].values)
            best = y.loc[y.ks_statistic.idxmin()]
            bs = y.sort_values("ks_statistic").groupby("simulation_id").head(1)
            b16, b50, b84 = np.percentile(bs.age_gyr, [16, 50, 84])
            out.append(f"  {q}: posterior {r['a']:.2f} +- {r['sd']:.2f} Gyr, median {r['q50']:.2f} (16-84% {r['q16']:.2f}-{r['q84']:.2f}); "
                       f"weight >= 14.5 Gyr {r['old']:.0%}, >= 16.5 Gyr {r['top']:.0%}; {r['nsets']} sets carry weight; null {r['m0']:.4f} +- {r['s0']:.4f}")
            out.append(f"       best cell {int(best.simulation_id)} {best.age_gyr:.1f} Gyr mu606 {best.distance_modulus:.3f} E {best.extinction_ebv:.3f} "
                       f"KS {best.ks_statistic:.4f} (p {np.mean(nb[q].values >= best.ks_statistic):.2f}); per-set best age {b50:.2f} (+{b84 - b50:.2f}/-{b50 - b16:.2f}), "
                       f"at >= 15 Gyr {np.mean(bs.age_gyr >= 15):.0%}")
            h, e = np.histogram(r["w"].age_gyr, bins=np.arange(7.95, 17.06, 0.2), weights=r["p"])
            ax.stairs(h / max(h.max(), 1e-12), e, color=COL[q], lw=2.4,
                      label=f"{q[1:]}th percentile KS: {r['a']:.1f} ± {r['sd']:.1f} Gyr, ≥ 14.5 Gyr {r['old']:.0%} ({r['nsets']} sets)")
        ax.axvspan(12.57 - 0.54, 12.57 + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
        ax.set_yticks([]); ax.set_ylim(0, 1.45); ax.set_xlabel("Age (Gyr)", color=INK); ax.legend(frameon=False, fontsize=8.5, loc="upper left")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_title(f"M30_W8, {lab}", fontsize=11, color=INK, loc="left")
    fig.suptitle(f"M30, W ext + age head v8 (MIST, {x.simulation_id.nunique()} sets): strict posterior with the 95th vs the 99th percentile 2D KS, "
                 "same cells, each with its own bootstrap null", fontsize=12, color=INK, x=0.01, ha="left")
    fig.subplots_adjust(left=0.02, right=0.99, top=0.87, bottom=0.1, wspace=0.05)
    fig.savefig(f"{HERE}/q99_w8full.png", dpi=115, facecolor="white")
    txt = "\n".join(out); open(f"{HERE}/q99_w8full.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    elif sys.argv[1] == "score":
        Q.score("M30", "W8", int(sys.argv[2]), int(sys.argv[3]))
    else:
        boot(int(sys.argv[2]), int(sys.argv[3]))
