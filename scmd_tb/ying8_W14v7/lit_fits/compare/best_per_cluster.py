#!/usr/bin/env python3
"""A concrete well-fitting example per cluster. For every finished fit (W, Ying's isochrones, DSEP4 real tracks where we
have them): the best cell (lowest 2D KS among the stored rows, inside Ying's box, below the fit's age limits), its z
against the fit's own bootstrap null and the bootstrap probability p = fraction of the 10,000 null KS values >= that KS
(high p = the data look like a random draw from that model). Per cluster, the best of these is drawn over the data with
the frozen production code and the fit's own setup: data and sCMD, share of stars per CMD region, cumulative F606W.
Plus each fit's age posterior (2026-12-18): the strict rule (lowest-KS cell per (set, age) with KS <= null mean + 3 sd,
weighted by the null-KDE density; posterior_lit.variant mode "flat"), in the same box and below the same age limits as
the best cell. 47 Tuc has no Ying box here: its posterior uses the production D17 box and age limits.
The data in the CMD panel are the fit stars: the raw photometry within +/-2 mag (F606W) of the SGB and the ridge
colour box, then within the ridge cut (width 0.15, blue stragglers boxed out); the sCMD gets the same window and cut.
    best_per_cluster.py -> best_per_cluster.txt, best_per_cluster/<CL>.png"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
S0 = "/dartfs-hpc/scratch/f007058/scmd_tb"; E8 = f"{S0}/ying8_W14v7"; LF = f"{E8}/lit_fits/fits"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/best_per_cluster"; os.makedirs(OUT, exist_ok=True)
INK, MUTED, GREY = "#1a1a1a", "#5f5e5a", "#b4b2a9"
COL = {"W (MIST)": "#9fc5f0", "W (Ying's colours)": "#257de0", "Ying's isochrones": "#f47230", "DSEP4 real tracks": "#1a1a1a"}
# cluster -> (Ying's box (mu, E), [(model label, refined dir, age-limits file or None)])
FITS = {
    "M30": (((14.6, 14.9), (0.0, 0.10)), [("W (MIST)", f"{E8}/fits/M30_refined", f"{E8}/fits/M30/age_limits.json"),
                                          ("W (Ying's colours)", f"{LF}/M30_WVC_refined", f"{LF}/M30_WVC_refined/age_limits.json"),
                                          ("Ying's isochrones", f"{LF}/M30_yingiso_refined", f"{LF}/M30_yingiso_refined/age_limits.json")]),
    "M55": (((13.8, 14.1), (0.08, 0.15)), [("W (MIST)", f"{E8}/fits/M55_refined", f"{E8}/fits/M55/age_limits.json"),
                                           ("Ying's isochrones", f"{LF}/M55_yingiso_refined", f"{LF}/M55_yingiso_refined/age_limits.json")]),
    "NGC4147": (((16.2, 16.5), (0.0, 0.03)), [("W (MIST)", f"{E8}/fits/NGC4147_refined", f"{E8}/fits/NGC4147/age_limits.json"),
                                              ("Ying's isochrones", f"{E8}/fits/NGC4147_yingiso_refined", f"{E8}/fits/NGC4147_yingiso/age_limits.json")]),
    "NGC5053": (((16.1, 16.4), (0.0, 0.03)), [("W (MIST)", f"{E8}/fits/NGC5053_refined", f"{E8}/fits/NGC5053/age_limits.json")]),
    "NGC5466": (((15.95, 16.25), (0.0, 0.03)), [("W (MIST)", f"{E8}/fits/NGC5466_refined", f"{E8}/fits/NGC5466/age_limits.json")]),
    "NGC6362": (((14.4, 14.8), (0.05, 0.10)), [("W (MIST)", f"{E8}/fits/NGC6362_refined", f"{E8}/fits/NGC6362/age_limits.json")]),
    "M15": (((15.3, 15.6), (0.08, 0.12)), [("W (MIST)", f"{S0}/m15_final_W14v7_1000_refined", f"{S0}/m15_final_W14v7_1000/m15_age_limits.json"),
                                           ("DSEP4 real tracks", f"{S0}/m15_final_mc_refined", f"{S0}/m15_final_mc/m15_age_limits_d4mc.json"),
                                           ("Ying's isochrones", f"{S0}/m15_final_yingiso_refined", None)]),
    "47Tuc": ((None, None), [("W (MIST)", f"{S0}/tuc_final_W14v7_refined", None), ("DSEP4 real tracks", f"{S0}/tuc_final_mc_refined", None)]),
}
# posterior only: 47 Tuc's production box and age limits (no Ying box above); Ying's M15 isochrones' own age limits
POST_BOX = {"47Tuc": ((13.15, 13.45), (0.0, 0.05))}
POST_LIM = {("47Tuc", "W (MIST)"): f"{S0}/tuc_final_W14v7/tuc_age_limits_W14v7.json",
            ("47Tuc", "DSEP4 real tracks"): f"{S0}/tuc_final_mc/tuc_age_limits_d4mc.json",
            ("M15", "Ying's isochrones"): "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json"}
YING_SD = {"M15": 0.39, "M30": 0.54, "M55": 0.56, "NGC4147": 0.54, "NGC5053": 0.54, "NGC5466": 0.73, "47Tuc": 0.76, "NGC6362": 0.98}  # Table 7
POST = {}
YING = {"M15": 13.39, "M30": 12.57, "M55": 12.22, "NGC4147": 12.48, "NGC5053": 13.14, "NGC5466": 11.82, "47Tuc": 11.76, "NGC6362": 11.61}
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
rows, out = [], []
for cl, (box, fits) in FITS.items():
    for lab, d, limf in fits:
        if not os.path.exists(f"{d}/combined_2d_ks_results.csv"):
            continue
        x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
        lim = None
        for p in (limf, f"{d}/age_limits.json"):
            if p and os.path.exists(p):
                lim = {int(k): v for k, v in json.load(open(p)).items()}; break
        if lim:
            x = x[x.age_gyr < x.simulation_id.map(lim).fillna(99) - 1e-6]
        if box[0] is not None:
            x = x[x.distance_modulus.between(box[0][0] - 1e-6, box[0][1] + 1e-6) & x.extinction_ebv.between(box[1][0] - 1e-6, box[1][1] + 1e-6)]
        null = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv").ks_statistic.values
        xp = x
        if (cl, lab) in POST_LIM:
            L = {int(k): v for k, v in json.load(open(POST_LIM[cl, lab])).items()}
            xp = xp[xp.age_gyr < xp.simulation_id.map(L).fillna(99) - 1e-6]
        if cl in POST_BOX:
            (m0, m1), (e0, e1) = POST_BOX[cl]
            xp = xp[xp.distance_modulus.between(m0 - 1e-6, m1 + 1e-6) & xp.extinction_ebv.between(e0 - 1e-6, e1 + 1e-6)]
        w = PL.variant(xp, PL.Kernel(null), null.mean(), null.std(), None, mode="flat")
        pw = w.P_KS_normalized.values / w.P_KS_normalized.sum(); am = float(np.sum(pw * w.age_gyr))
        POST[cl, lab] = dict(age=w.age_gyr.values, p=pw, mean=am, sd=float(np.sqrt(np.sum(pw * (w.age_gyr - am) ** 2))),
                             n=int(w.simulation_id.nunique()), nall=int(x.simulation_id.nunique()))
        b = x.loc[x.ks_statistic.idxmin()]
        # also: how many (set, age) best cells have p >= 0.3 and their age spread (is the best cell typical?)
        bb = x.sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr"])
        pv = np.array([np.mean(null >= k) for k in bb.ks_statistic.values[:2000]])
        good = bb.iloc[:len(pv)][pv >= 0.3]
        rows.append(dict(cluster=cl, model=lab, dir=d, run=int(b.simulation_id), age=float(b.age_gyr), mu=float(b.distance_modulus),
                         E=float(b.extinction_ebv), ks=float(b.ks_statistic), z=(b.ks_statistic - null.mean()) / null.std(),
                         p=float(np.mean(null >= b.ks_statistic)), n_good=len(good),
                         good_age_med=float(good.age_gyr.median()) if len(good) else np.nan,
                         good_age_lo=float(good.age_gyr.quantile(0.16)) if len(good) else np.nan,
                         good_age_hi=float(good.age_gyr.quantile(0.84)) if len(good) else np.nan))
R = pd.DataFrame(rows)
out.append("best cell per fit (inside Ying's box, below the age limits); p = bootstrap probability P(null KS >= KS); "
           "'good' = (set, age) best cells with p >= 0.3, their age median and 16-84 %")
for _, r in R.iterrows():
    out.append(f"{r.cluster:8s} {r.model:20s}: set {r.run} {r.age:5.1f} Gyr mu {r.mu:.2f} E {r.E:.3f}  KS {r.ks:.4f}  z {r.z:+.2f}  p {r.p:.2f}"
               f"  | good cells {r.n_good:4d}, age {r.good_age_med:5.1f} ({r.good_age_lo:.1f}-{r.good_age_hi:.1f})  | Ying 2025 {YING[r.cluster]}")
out.append("\nage posterior per fit (strict rule, same box and age limits; 47 Tuc: production D17 box): mean +- sd, sets carrying weight")
for (cl, lab), q in POST.items():
    out.append(f"{cl:8s} {lab:20s}: {q['mean']:5.2f} +- {q['sd']:.2f} Gyr  ({q['n']} of {q['nall']} sets)  | Ying 2025 {YING[cl]} +- {YING_SD[cl]}")
open(f"{HERE}/best_per_cluster.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))

# ----- one figure per cluster: the best fit of each model over the data
for cl, g in R.groupby("cluster", sort=False):
    fig, A = plt.subplots(2, 2, figsize=(15, 11)); axs = [A[0, 0], A[1, 0], A[1, 1], A[0, 1]]
    for ax in axs:
        ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    best = g.loc[g.p.idxmax()]
    sh = {}
    for _, r in g.iterrows():
        js = json.load(open(f"{r.dir}/setup.json"))
        S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__}); ctx = context(S)
        _, make = ctx.model(int(r.run), float(r.age))
        cats = [make(np.random.RandomState(S.crn_seed + k), r.mu, r.E) for k in range(8)]
        p = ctx.points(np.vstack([c for c in cats if c is not None])); p = p[_window(p, S.ks_window)]
        obs = ctx.obs3
        sgb = S.sgb_v
        REG = [("RGB", -9, sgb - 0.4), ("SGB", sgb - 0.4, sgb + 0.15), ("turnoff", sgb + 0.15, sgb + 0.95), ("upper MS", sgb + 0.95, sgb + 1.55), ("lower MS", sgb + 1.55, 99)]
        share = lambda q: np.array([np.mean((q[:, 1] >= lo) & (q[:, 1] < hi)) for _, lo, hi in REG])
        sh["data"] = share(obs); sh[r.model] = share(p)
        lab = f"{r.model}: {r.age:.1f} Gyr, μ {r.mu:.2f}, E {r.E:.3f}, KS {r.ks:.4f}, p {r.p:.2f}"
        if r.model == best.model:
            axs[0].scatter(obs[:, 0], obs[:, 1], s=2, color=GREY, lw=0, label=f"{cl} data ({len(obs)} stars)")
            q = p[np.random.default_rng(0).choice(len(p), min(len(p), 6000), replace=False)]
            axs[0].scatter(q[:, 0], q[:, 1], s=1.5, color=COL[r.model], lw=0, alpha=0.5, label=lab)
            axs[0].set_ylim(obs[:, 1].max() + 0.1, obs[:, 1].min() - 0.1); axs[0].set_xlim(np.percentile(obs[:, 0], 0.5) - 0.05, np.percentile(obs[:, 0], 99.5) + 0.05)
        vv = np.linspace(obs[:, 1].min(), obs[:, 1].max(), 300)
        cd = lambda q: np.searchsorted(np.sort(q[:, 1]), vv) / len(q)
        axs[2].plot(vv, cd(p) - cd(obs), color=COL[r.model], lw=2, label=lab)
    axs[0].set_xlabel("F606W − F814W", color=INK); axs[0].set_ylabel("F606W", color=INK)
    axs[0].set_title(f"best fit: {best.model} (bootstrap p {best.p:.2f})", fontsize=10, color=INK, loc="left")
    axs[0].legend(frameon=False, fontsize=7, loc="lower left", markerscale=4)
    keys = ["data"] + [m for m in g.model]
    xx = np.arange(5); wdt = 0.8 / len(keys)
    for j, k in enumerate(keys):
        axs[1].bar(xx + (j - (len(keys) - 1) / 2) * wdt, sh[k], width=wdt, color=GREY if k == "data" else COL[k], label=k)
    axs[1].set_xticks(xx); axs[1].set_xticklabels(["RGB", "SGB", "turnoff", "upper MS", "lower MS"], color=INK)
    axs[1].set_ylabel("share of stars", color=INK); axs[1].legend(frameon=False, fontsize=8)
    axs[1].set_title("stars per CMD region at each model's best cell", fontsize=10, color=INK, loc="left")
    axs[2].axhline(0, color=MUTED, lw=0.8); axs[2].set_xlabel("F606W", color=INK); axs[2].set_ylabel("cumulative fraction: model − data", color=INK)
    axs[2].set_title("cumulative magnitude distribution vs data", fontsize=10, color=INK, loc="left"); axs[2].legend(frameon=False, fontsize=7)
    # age posterior of every fit of this cluster
    ax = axs[3]; ya, ys = YING[cl], YING_SD[cl]
    ax.axvspan(ya - ys, ya + ys, color="#e6e5e1", lw=0, zorder=0, label=f"Ying et al. 2025: {ya:.2f} ± {ys:.2f} Gyr")
    lo = min(ya - ys, *(POST[cl, m]["age"].min() for m in g.model)) - 0.4
    hi = max(ya + ys, *(POST[cl, m]["age"].max() for m in g.model)) + 0.4
    bins = np.arange(np.floor(lo * 5) / 5 - 0.05, hi + 0.2, 0.2)
    for _, r in g.iterrows():
        q = POST[cl, r.model]
        y, e = np.histogram(q["age"], bins=bins, weights=q["p"])
        ax.stairs(y / y.max(), e, color=COL[r.model], lw=2.4, label=f"{r.model}: {q['mean']:.2f} ± {q['sd']:.2f} Gyr ({q['n']} sets)")
        ax.plot([r.age], [1.06], marker="v", ms=9, color=COL[r.model], mec="white", mew=1, clip_on=False)
    ax.set_xlim(bins[0], bins[-1]); ax.set_ylim(0, 1.5); ax.set_yticks([]); ax.set_xlabel("Age (Gyr)", color=INK)
    ax.set_title("age posterior of each model (triangles: its best cell)" + (", production D17 box" if cl in POST_BOX else ", Ying's box"),
                 fontsize=10, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle(f"{cl}: the best-fitting isochrone of each model in Ying's box (Ying 2025: {YING[cl]} Gyr)", fontsize=12, color=INK, x=0.01, ha="left")
    fig.text(0.01, 0.005, "Data: fit stars after the cuts (F606W within ±2 mag of the SGB, ridge cut of width 0.15, blue stragglers boxed out); "
             "the sCMD gets the same window and cut.", fontsize=8, color=MUTED)
    fig.subplots_adjust(left=0.06, right=0.99, top=0.93, bottom=0.06, wspace=0.18, hspace=0.25)
    fig.savefig(f"{OUT}/{cl}.png", dpi=115, facecolor="white"); plt.close(fig)
    print("saved", cl, flush=True)
