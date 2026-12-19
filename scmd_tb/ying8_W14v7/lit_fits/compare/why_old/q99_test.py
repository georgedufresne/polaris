#!/usr/bin/env python3
"""Test: the 2D KS as the 99th percentile of |ECDF diff| (M. Ying's choice, stats.ks_2d) instead of our 95th.
Everything else is the frozen production code and each fit's own setup; one change, the percentile.
  score  re-scores stored cells with the frozen code and keeps the whole |ECDF diff| summary of each: the 95th (must
         reproduce the stored KS exactly), 97th, 99th percentiles and the max. Cells: for each shared set and each age
         on a 0.4 Gyr grid (10.0-16.8, present in every fit's age grid), the K = 5 stored cells with the lowest stored KS
         (the optimum's neighbourhood: the q99 optimum is searched among them, not over the whole grid).
         M30: the 60 fine-mass DSEP4 sets; M15: 100 of the 500 DSEP4 sets (random, seed 0). Ying's box (M15: E 0-0.12).
  boot   the bootstrap null at each fit's own production bootstrap cell (bootstrap_summary.json; fresh reference and
         AST resampling, as production), realisations 0..NBOOT-1, keeping q95 (must reproduce the production null's
         first NBOOT values) and q99 from the same draws.
  summary  per model and cluster, on the same cells: the strict posterior (posterior_lit.variant mode "flat") with q95
         and with q99 (each with its own null), the per-set young-vs-old comparison, pass rates.
    q99_test.py score CL MODEL TASK NTASKS | boot CL MODEL TASK NTASKS | summary
    -> q99/score_<CL>_<MODEL>_<TASK>.csv, q99/boot_<CL>_<MODEL>_<TASK>.csv, q99_summary.txt, q99_posteriors.png"""
import glob, json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
from isochronetoolbox.scmd.stats import ks_2d  # noqa: E402
from isochronetoolbox.scmd import bootstrap as B  # noqa: E402
S0 = "/dartfs-hpc/scratch/f007058/scmd_tb"; LF = f"{S0}/ying8_W14v7/lit_fits/fits"; HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/q99"; os.makedirs(OUT, exist_ok=True)
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
K, NBOOT = 5, 1000
AGES = np.round(np.arange(10.0, 16.81, 0.4), 1)
CASES = {
    "M30": dict(box=((14.6, 14.9), (0.0, 0.10)), pub=12.57, old=15.0, young=(11.6, 13.6),
                sets=[int(r) for r in open(f"{LF}/M30_D4F.runs_ok").read().split()],
                models={"W": (f"{LF}/M30_WVC_refined", f"{LF}/M30_WVC_refined/age_limits.json"),
                        "DSEP4": (f"{LF}/M30_D4F_refined", f"{LF}/M30_D4F.age_limits.json"),
                        "Ying": (f"{LF}/M30_yingiso_refined", f"{LF}/M30_yingiso_refined/age_limits.json")}),
    "M15": dict(box=((15.3, 15.6), (0.0, 0.12)), pub=13.39, old=14.5, young=(12.4, 14.4),
                sets=sorted(np.random.default_rng(0).choice([int(r) for r in open(f"{S0}/m15_final_mc/runs.txt").read().split()], 100, replace=False).tolist()),
                models={"W": (f"{S0}/m15_final_W14v7_1000_refined", f"{S0}/m15_final_W14v7_1000/m15_age_limits.json"),
                        "DSEP4": (f"{S0}/m15_final_mc_refined", f"{S0}/m15_final_mc/m15_age_limits_d4mc.json"),
                        "Ying": (f"{S0}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json")}),
}


def setup(d, q=95.0):
    js = json.load(open(f"{d}/setup.json"))
    return Setup(**dict({k: v for k, v in js.items() if k in Setup.__dataclass_fields__}, ks_percentile=q))


def cells(cl, m):
    c = CASES[cl]; d, lim = c["models"][m]; box = c["box"]
    x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
    if lim and os.path.exists(lim):
        L = {int(k): v for k, v in json.load(open(lim)).items()}; x = x[x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6]
    x = x[x.simulation_id.isin(c["sets"]) & np.isin(np.round(x.age_gyr, 1), AGES)
          & x.distance_modulus.between(box[0][0] - 1e-6, box[0][1] + 1e-6) & x.extinction_ebv.between(box[1][0] - 1e-6, box[1][1] + 1e-6)]
    x = x.sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    return x.groupby(["simulation_id", "age_gyr"], sort=True).head(K).sort_values(["simulation_id", "age_gyr", "ks_statistic"])


def summ(d):
    return dict(q95=np.percentile(d, 95), q97=np.percentile(d, 97), q99=np.percentile(d, 99), qmax=d.max())


def score(cl, m, task, ntask):
    x = cells(cl, m)
    keys = list(x.groupby(["simulation_id", "age_gyr"]).groups)[task::ntask]
    f = f"{OUT}/score_{cl}_{m}_{task}.csv"
    done = set()
    if os.path.exists(f):
        y = pd.read_csv(f); done = set(zip(y.simulation_id, y.age_gyr))
    S = setup(CASES[cl]["models"][m][0]); ctx = context(S)
    t0 = time.time(); n = 0
    for run, age in keys:
        if (run, age) in done:
            continue
        _, make = ctx.model(int(run), float(age))
        rows = []
        for _, r in x[(x.simulation_id == run) & (x.age_gyr == age)].iterrows():
            cat = make(np.random.RandomState(S.crn_seed), float(r.distance_modulus), float(r.extinction_ebv))
            if cat is None:
                continue
            sim = ctx.points(cat); sim = sim[_window(sim, S.ks_window)]
            _, dd = ks_2d(ctx.obs3, sim, ctx.obs3_cdf, 95.0)
            rows.append(dict(simulation_id=int(run), age_gyr=float(age), distance_modulus=float(r.distance_modulus),
                             extinction_ebv=float(r.extinction_ebv), ks_stored=float(r.ks_statistic), **summ(dd)))
            n += 1
        pd.DataFrame(rows).to_csv(f, mode="a", header=not os.path.exists(f), index=False)
        print(f"{run} {age}: {len(rows)} cells, {(time.time() - t0) / max(n, 1):.2f} s/cell", flush=True)


def boot(cl, m, task, ntask):
    d = CASES[cl]["models"][m][0]; b = json.load(open(f"{d}/bootstrap_summary.json"))
    S = setup(d, 99.0); ctx = context(S)
    ids = list(range(NBOOT))[task::ntask]
    f = f"{OUT}/boot_{cl}_{m}_{task}.csv"
    if os.path.exists(f):
        ids = sorted(set(ids) - set(pd.read_csv(f).bootstrap_number))
    for i in ids:
        r = B.realisations(ctx, int(b["simulation_id"]), float(b["age_gyr"]), float(b["distance_modulus"]), float(b["extinction_ebv"]),
                           [i], resample_ast=bool(b.get("resample_ast", True)), fresh_reference=bool(b.get("fresh_reference", True)))[0]
        pd.DataFrame([dict(bootstrap_number=i, q99=r["ks_statistic"], q95=r["p95_diff"])]).to_csv(f, mode="a", header=not os.path.exists(f), index=False)
        print(f"boot {i}: q99 {r['ks_statistic']:.5f} q95 {r['p95_diff']:.5f}", flush=True)


def summary():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
    import posterior_lit as PL
    INK, MUTED = "#1a1a1a", "#5f5e5a"; C = {"W": "#257de0", "DSEP4": INK, "Ying": "#f47230"}
    out = []; fig, axs = plt.subplots(2, 2, figsize=(15, 9.5))
    for ci, (cl, c) in enumerate(CASES.items()):
        out.append(f"===== {cl}: {len(c['sets'])} sets, ages {AGES[0]}-{AGES[-1]} every 0.4, {K} best stored cells per (set, age); published {c['pub']}")
        for qi, q in enumerate(("q95", "q99")):
            ax = axs[ci, qi]
            for m in c["models"]:
                fs, fb = glob.glob(f"{OUT}/score_{cl}_{m}_*.csv"), glob.glob(f"{OUT}/boot_{cl}_{m}_*.csv")
                if not fs or not fb:
                    continue
                x = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True); nb = pd.concat([pd.read_csv(f) for f in fb], ignore_index=True)
                if qi == 0:
                    prod = pd.read_csv(f"{c['models'][m][0]}/bootstrap_2d_ks_results.csv").sort_values("bootstrap_number")
                    pm = prod.set_index("bootstrap_number").ks_statistic.reindex(nb.bootstrap_number).values
                    out.append(f"  {m:6s}: {len(x)} cells re-scored, max |q95 - stored| {np.abs(x.q95 - x.ks_stored).max():.2e}; "
                               f"{len(nb)} null draws, max |q95 - production null| {np.nanmax(np.abs(nb.q95.values - pm)):.2e}")
                null = nb[q].values; m0, s0 = null.mean(), null.std()
                y = x.rename(columns={q: "ks_statistic"})[COLS]
                w = PL.variant(y, PL.Kernel(null), m0, s0, None, mode="flat")
                p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = float(np.sum(p * w.age_gyr)); sd = float(np.sqrt(np.sum(p * (w.age_gyr - a) ** 2)))
                best = y.groupby(["simulation_id", "age_gyr"]).ks_statistic.min().unstack()
                yg = best.loc[:, [a_ for a_ in best.columns if c["young"][0] <= a_ <= c["young"][1]]].min(axis=1)
                od = best.loc[:, [a_ for a_ in best.columns if a_ >= c["old"]]].min(axis=1)
                both = pd.DataFrame({"y": yg, "o": od}).dropna()
                out.append(f"    {q}: null {m0:.4f} +- {s0:.4f}; posterior {a:.2f} +- {sd:.2f} Gyr ({w.simulation_id.nunique()} sets carry weight); "
                           f"old beats young in {np.mean(both.o < both.y):.0%} of {len(both)} sets; median (young - old)/sd {np.median((both.y - both.o) / s0):+.2f}; "
                           f"pass 3 sd: young {np.mean(both.y <= m0 + 3 * s0):.0%}, old {np.mean(both.o <= m0 + 3 * s0):.0%}; "
                           f"best cell {y.loc[y.ks_statistic.idxmin()].age_gyr:.1f} Gyr, p {np.mean(null >= y.ks_statistic.min()):.2f}")
                bins = np.arange(9.8, 17.21, 0.4)
                h, e = np.histogram(w.age_gyr, bins=bins, weights=p)
                ax.stairs(h / max(h.max(), 1e-12), e, color=C[m], lw=2.3, label=f"{m}: {a:.1f} ± {sd:.1f} Gyr ({w.simulation_id.nunique()} sets pass)")
            ax.axvline(c["pub"], color=MUTED, lw=1, ls="--", label=f"Ying 2025: {c['pub']}")
            ax.set_yticks([]); ax.set_ylim(0, 1.4); ax.set_xlabel("Age (Gyr)", color=INK); ax.legend(frameon=False, fontsize=8, loc="upper left")
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_title(f"{cl}: 2D KS = {q[1:]}th percentile of |ECDF diff|" + (" (ours)" if q == "q95" else " (Ying's)"), fontsize=10, color=INK, loc="left")
    fig.suptitle("The 95th vs the 99th percentile 2D KS: same cells, same sets, each with its own bootstrap null", fontsize=12, color=INK, x=0.01, ha="left")
    fig.subplots_adjust(left=0.03, right=0.99, top=0.9, bottom=0.07, hspace=0.35, wspace=0.08)
    fig.savefig(f"{HERE}/q99_posteriors.png", dpi=115, facecolor="white")
    txt = "\n".join(out); open(f"{HERE}/q99_summary.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary()
    else:
        {"score": score, "boot": boot}[sys.argv[1]](sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))
