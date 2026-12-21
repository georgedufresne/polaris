#!/usr/bin/env python3
"""The 95th vs the 99th percentile 2D KS on the M30 test sets, with H and the v8 W fits (2026-12-20; user: "test just
with the 50 ... what the posterior looks like if we do ks 99 instead of 95 ... does it cut off the 15-17 Gyr spike";
top priority). One change: the percentile.
Method = ../why_old/q99_test.py (its score/cells functions are used as they are): for each of the 60 fine-mass DSEP4 sets
and each age 10.0-16.8 every 0.4, the K = 5 stored cells with the lowest stored KS (Ying's box) are re-scored with the
frozen code, keeping the 95th (must reproduce the stored KS) and the 99th percentile; a 1000-draw bootstrap null at each
fit's bootstrap cell (fresh reference, AST resampling) gives q95 and q99 from the same draws.
New models here (results in q99/): H8S, W8S, W8E, W8H. W v7 (M30_WVC cells), DSEP4 and Ying's isochrones were scored the same way in ../why_old/q99
on the same 60 sets and are reused. M30_W8S has no bootstrap yet: its cell is the one the driver chose (driver.log).
Summary on the 50 sets every v8 fit kept (compare_h8.py's set), each model with its own null.
    q99_h.py score MODEL TASK NTASKS | boot MODEL TASK NTASKS | summary   -> q99/*.csv, q99_h.txt, q99_h.png"""
import glob, importlib.util, json, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
WO = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/why_old"
spec = importlib.util.spec_from_file_location("q99_test", f"{WO}/q99_test.py"); Q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(Q)
SETS60 = [int(r) for r in open(f"{LF}/M30_D4F.runs_ok").read().split()]
NEW = {"H8S": f"{LF}/M30_H8S_refined", "W8S": f"{LF}/M30_W8S_refined", "W8E": f"{LF}/M30_W8E_refined", "W8H": f"{LF}/M30_W8H_refined"}
CELL = {"W8S": dict(simulation_id=20264, age_gyr=11.6, distance_modulus=14.84, extinction_ebv=0.034, resample_ast=True, fresh_reference=True)}
Q.OUT = f"{HERE}/q99"; os.makedirs(Q.OUT, exist_ok=True)
Q.CASES = {"M30": dict(Q.CASES["M30"], sets=SETS60, models={m: (d, f"{d}/age_limits.json") for m, d in NEW.items()})}


def boot(m, task, ntask):
    d = NEW[m]
    b = json.load(open(f"{d}/bootstrap_summary.json")) if os.path.exists(f"{d}/bootstrap_summary.json") else CELL[m]
    S = Q.setup(d, 99.0); ctx = Q.context(S)
    ids = list(range(Q.NBOOT))[task::ntask]
    f = f"{Q.OUT}/boot_M30_{m}_{task}.csv"
    if os.path.exists(f):
        ids = sorted(set(ids) - set(pd.read_csv(f).bootstrap_number))
    for i in ids:
        r = Q.B.realisations(ctx, int(b["simulation_id"]), float(b["age_gyr"]), float(b["distance_modulus"]), float(b["extinction_ebv"]),
                             [i], resample_ast=bool(b.get("resample_ast", True)), fresh_reference=bool(b.get("fresh_reference", True)))[0]
        pd.DataFrame([dict(bootstrap_number=i, q99=r["ks_statistic"], q95=r["p95_diff"])]).to_csv(f, mode="a", header=not os.path.exists(f), index=False)


def summary():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
    import posterior_lit as PL
    INK, MUTED = "#1a1a1a", "#5f5e5a"
    MODELS = [("W v7 production", WO + "/q99", "W", "#9cc5f0"), ("W, age head v8 only (our Z)", Q.OUT, "W8H", "#4f93e0"),
              ("W ext + v8 (our Z)", Q.OUT, "W8E", "#0b3f8a"), ("W ext + v8 (Ying's Z)", Q.OUT, "W8S", "#5b2a86"),
              ("H + v8 (Ying's Z)", Q.OUT, "H8S", "#1f9e57"), ("DSEP4 real tracks", WO + "/q99", "DSEP4", INK),
              ("Ying's isochrones", WO + "/q99", "Ying", "#f47230")]
    common = set(SETS60)
    for f in ("M30_W8B", "M30_W8H", "M30_W8E", "M30_W8S", "M30_H8S", "M30_D4F", "M30_yingiso"):
        p = f"{LF}/{f}_refined/combined_2d_ks_results.csv"
        if os.path.exists(p):
            common &= set(pd.read_csv(p, usecols=["simulation_id"]).simulation_id.unique())
    c = Q.CASES["M30"]
    out = [f"M30, Ying's box, {len(common)} sets kept by every fit; ages 10.0-16.8 every 0.4; {Q.K} best stored cells per (set, age); "
           f"Ying 2025 {c['pub']}; weight 'old' = ages >= 14.5 Gyr"]
    fig, axs = plt.subplots(1, 2, figsize=(17, 6.2), sharey=True); H99 = []
    for qi, q in enumerate(("q95", "q99")):
        ax = axs[qi]
        for lab, od, m, col in MODELS:
            fs, fb = glob.glob(f"{od}/score_M30_{m}_*.csv"), glob.glob(f"{od}/boot_M30_{m}_*.csv")
            if not fs or not fb:
                out.append(f"  {lab}: not finished"); continue
            x = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True); nb = pd.concat([pd.read_csv(f) for f in fb], ignore_index=True)
            x = x[x.simulation_id.isin(common)]
            if qi == 0:
                out.append(f"  {lab}: {len(x)} cells, max |q95 - stored| {np.abs(x.q95 - x.ks_stored).max():.1e}; {len(nb)} null draws")
            null = nb[q].values; m0, s0 = null.mean(), null.std()
            y = x.rename(columns={q: "ks_statistic"})[Q.COLS]
            w = PL.variant(y, PL.Kernel(null), m0, s0, None, mode="flat")
            p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = float(np.sum(p * w.age_gyr)); sd = float(np.sqrt(np.sum(p * (w.age_gyr - a) ** 2)))
            old = float(np.sum(p[w.age_gyr.values >= 14.5]))
            out.append(f"    {q} {lab:28s}: posterior {a:5.2f} +- {sd:.2f} Gyr, {w.simulation_id.nunique():2d} sets carry weight, weight >= 14.5 Gyr {old:4.0%}; "
                       f"null {m0:.4f} +- {s0:.4f}; best cell {y.loc[y.ks_statistic.idxmin()].age_gyr:.1f} Gyr p {np.mean(null >= y.ks_statistic.min()):.2f}")
            h, e = np.histogram(w.age_gyr, bins=np.arange(9.8, 17.21, 0.4), weights=p)
            if q == "q99":
                H99.append((lab, col, h, e, a, sd, old, w.simulation_id.nunique()))
            ax.stairs(h / max(h.max(), 1e-12), e, color=col, lw=2.2, label=f"{lab}: {a:.1f} ± {sd:.1f} Gyr, old {old:.0%} ({w.simulation_id.nunique()} sets)")
        ax.axvspan(c["pub"] - 0.54, c["pub"] + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
        ax.set_yticks([]); ax.set_ylim(0, 1.55); ax.set_xlabel("Age (Gyr)", color=INK); ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.set_title(f"2D KS = {q[1:]}th percentile of |ECDF difference|" + (" (ours)" if q == "q95" else " (Ying's)"), fontsize=11, color=INK, loc="left")
    fig.suptitle(f"M30, {len(common)} physics sets, Ying's box: posterior with the 95th vs the 99th percentile KS (each with its own null)",
                 fontsize=12, color=INK, x=0.01, ha="left")
    fig.subplots_adjust(left=0.02, right=0.99, top=0.88, bottom=0.1, wspace=0.05)
    fig.savefig(f"{HERE}/q99_h.png", dpi=115, facecolor="white")
    # 2026-12-20 (user: "a plot of those posteriors"): the 99th-percentile posteriors alone, one panel
    f2, ax = plt.subplots(figsize=(11, 5.6))
    for lab, col, h, e, a, sd, old, n in H99:
        ax.stairs(h / max(h.max(), 1e-12), e, color=col, lw=2.4, ls="--" if "our Z" in lab and "ext" in lab else "-",
                  label=f"{lab}: {a:.1f} ± {sd:.1f} Gyr, ≥ 14.5 Gyr {old:.0%} ({n} sets pass)")
    ax.axvspan(c["pub"] - 0.54, c["pub"] + 0.54, color="#e6e5e1", lw=0, zorder=0, label="Ying et al. 2025: 12.57 ± 0.54 Gyr")
    ax.set_yticks([]); ax.set_ylim(0, 1.5); ax.set_xlabel("Age (Gyr)", color=INK); ax.spines[["top", "right", "left"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax.set_title(f"M30 age posteriors with the 99th-percentile 2D KS (Ying's choice), same {len(common)} physics sets, data, box and pipeline",
                 fontsize=11, color=INK, loc="left")
    f2.tight_layout(); f2.savefig(f"{HERE}/q99_only.png", dpi=120, facecolor="white")
    txt = "\n".join(out); open(f"{HERE}/q99_h.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    elif sys.argv[1] == "score":
        Q.score("M30", sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    else:
        boot(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
