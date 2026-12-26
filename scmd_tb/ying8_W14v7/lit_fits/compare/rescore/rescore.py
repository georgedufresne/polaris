#!/usr/bin/env python3
"""Rescoring tests 6 and 7 (2026-12-25; user: "try your hardest", after the menu of ways to get a reasonable age for all of
Ying's clusters without fixing distance and reddening and without retraining). Posterior rule, nulls and code are
production's (frozen isochronetoolbox.scmd, crn draws, strict posterior: lowest-KS cell per (set, age), cut mean + 3 sd of
the null, null-KDE weight); two pieces are changed, one at a time and then together:
  7. mass-function slope as a nuisance parameter: each cell is re-drawn with the fit's slope + (0, +0.5, +0.8, +1.2)
     (M30: -0.8 production / -0.3 / 0.0 / +0.4; Cadelano et al. 2020 find the slope flattening inward to about +0.45 in
     M30's core, and ymatch/goodmodel found +0.4 preferred by every model on 6 sets; 2026-12-25 why_old_map: the young fits
     fail on the main-sequence star counts below the TO, which the old fits absorb, while the old fits are worse on the
     SGB/RGB); each slope has its own bootstrap null; "MF marginal" sums the null-KDE likelihood over the four slopes.
  6. region-split statistic: the KS window is split at the observed turnoff (TO = bluest point of the observed ridge):
     SGB+RGB (v < TO - 0.5), turnoff (TO - 0.5 to TO + 0.6), main sequence (v > TO + 0.6); the 2D KS (95th percentile)
     is computed in each region separately (each region's own ECDFs), standardised by that region's null (mean, sd from
     the bootstrap at the same slope), and Z = max over regions; Z's null = the same max over the bootstrap draws. Each
     region then counts equally, whatever its star count (M30: 779 / 3142 / 4519 stars), and the relative numbers of
     stars between regions (set by the mass function) no longer enter.
  Diagnostics: each region alone, and Z without the main sequence.
Cells: per set and age (ages 9.0-17.0 every 0.2, under the fit's age limits), the 3 stored cells with the lowest KS over
the whole grid plus the 2 lowest inside the literature bounds (E68 >= E68 - 3 sd, mu0 = mu606 - 2.68 E68 within +-3 sd),
so the bounded posteriors are not under-sampled (the q99 box lesson). Slope offset 0 must reproduce the stored KS and the
production null.
    rescore.py cells FIT | score FIT TASK NTASKS | boot FIT TASK NTASKS | summary FIT
    -> rescore/<FIT>/{cells.csv, regions.json, score_*.csv, boot_*.csv}, rescore_<FIT>.txt, rescore_<FIT>.png"""
import glob, json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
from isochronetoolbox.scmd.stats import ks_2d, rank2d  # noqa: E402
from isochronetoolbox.scmd import bootstrap as B  # noqa: E402
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; sys.path.insert(0, LF)
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
AGES = np.round(np.arange(9.0, 17.01, 0.2), 1)
K_ALL, K_LIT, NBOOT = 3, 2, 1000
DSLOPE = {"0": 0.0, "p": 0.5, "q": 0.8, "r": 1.2}       # offsets from the fit's slope (M30: -0.8, -0.3, 0.0, +0.4)
REG = ("rgb", "to", "ms")


def fitdir(fit):
    return f"{LF}/fits/{fit}_refined"


def outdir(fit):
    d = f"{HERE}/{fit}"; os.makedirs(d, exist_ok=True); return d


def cluster(fit):
    return PL.SPEC.get(fit, {}).get("cluster", fit.split("_")[0].replace("M55A", "M55"))


def setup(fit):
    js = json.load(open(f"{fitdir(fit)}/setup.json"))
    return Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})


def bounds(fit):
    pr = PL.prior_of(cluster(fit))
    return max(0.0, pr["E68"] - 3 * pr["E68_sd"]), pr["mu0"] - 3 * pr["mu0_sd"], pr["mu0"] + 3 * pr["mu0_sd"]


def in_lit(fit, d):
    elo, mlo, mhi = bounds(fit)
    mu0 = d.distance_modulus - PL.R * d.extinction_ebv
    return ((d.extinction_ebv >= elo - 1e-9) & mu0.between(mlo - 1e-9, mhi + 1e-9)).values


def regions(ctx):
    """Region edges in the observed magnitude: the turnoff is the bluest point of the observed ridge (median colour in
    0.05-mag bins, running median over 5 bins)."""
    c, v = ctx.obs3[:, 0], ctx.obs3[:, 1]
    b = np.arange(v.min(), v.max() + 0.05, 0.05); mid = 0.5 * (b[1:] + b[:-1])
    med = np.array([np.median(c[(v >= b[i]) & (v < b[i + 1])]) if ((v >= b[i]) & (v < b[i + 1])).sum() > 5 else np.nan
                    for i in range(len(mid))])
    sm = np.array([np.nanmedian(med[max(0, i - 2):i + 3]) for i in range(len(med))])
    vto = float(mid[np.nanargmin(sm)])
    return {"v_to": vto, "edges": [vto - 0.5, vto + 0.6]}


def split(pts, edges):
    v = pts[:, 1]
    return [pts[v < edges[0]], pts[(v >= edges[0]) & (v < edges[1])], pts[v >= edges[1]]]


def ks_regions(ref_parts, ref_cdfs, sim, edges):
    out = []
    for rp, rc, sp in zip(ref_parts, ref_cdfs, split(sim, edges)):
        out.append(ks_2d(rp, sp, rc, 95.0)[0] if len(sp) >= 10 else 1.0)
    return out


def cells(fit):
    D = fitdir(fit)
    x = pd.read_csv(f"{D}/combined_2d_ks_results.csv", usecols=COLS)
    lim = f"{D}/age_limits.json"
    if os.path.exists(lim):
        L = {int(k): v for k, v in json.load(open(lim)).items()}; x = x[x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6]
    runs = [int(r) for r in open(f"{D}/runs.txt").read().split()]
    x = x[x.simulation_id.isin(runs) & np.isin(np.round(x.age_gyr, 1), AGES)]
    x = x.sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    a = x.groupby(["simulation_id", "age_gyr"], sort=True).head(K_ALL).assign(sel="all")
    b = x[in_lit(fit, x)].groupby(["simulation_id", "age_gyr"], sort=True).head(K_LIT).assign(sel="lit")
    c = pd.concat([a, b]).drop_duplicates(["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"], keep="first")
    c = c.sort_values(["simulation_id", "age_gyr", "ks_statistic"])
    O = outdir(fit); c.to_csv(f"{O}/cells.csv", index=False)
    S = setup(fit); ctx = context(S); r = regions(ctx)
    r.update(n=[len(p) for p in split(ctx.obs3, r["edges"])], imf_slope=S.imf_slope)
    json.dump(r, open(f"{O}/regions.json", "w"), indent=1)
    print(f"{fit}: {len(c)} cells, {c.groupby(['simulation_id', 'age_gyr']).ngroups} (set, age) pairs, {c.simulation_id.nunique()} sets; regions {r}")


def score(fit, task, ntask):
    O = outdir(fit); x = pd.read_csv(f"{O}/cells.csv"); R = json.load(open(f"{O}/regions.json"))
    keys = list(x.groupby(["simulation_id", "age_gyr"]).groups)[task::ntask]
    f = f"{O}/score_{task}.csv"; done = set()
    if os.path.exists(f):
        y = pd.read_csv(f); done = set(zip(y.simulation_id, y.age_gyr))
    S = setup(fit); s0 = S.imf_slope; ctx = context(S)
    parts = split(ctx.obs3, R["edges"]); pcdf = [rank2d(p) / len(p) for p in parts]
    t0 = time.time(); n = 0
    for run, age in keys:
        if (run, age) in done:
            continue
        _, make = ctx.model(int(run), float(age))
        rows = []
        for _, r in x[(x.simulation_id == run) & (x.age_gyr == age)].iterrows():
            row = dict(simulation_id=int(run), age_gyr=float(age), distance_modulus=float(r.distance_modulus),
                       extinction_ebv=float(r.extinction_ebv), ks_stored=float(r.ks_statistic), sel=r.sel)
            for tag, ds in DSLOPE.items():
                ctx.s.imf_slope = s0 + ds
                cat = make(np.random.RandomState(S.crn_seed), float(r.distance_modulus), float(r.extinction_ebv))
                if cat is None:
                    row.update({f"ks_{tag}": 1.0, **{f"{g}_{tag}": 1.0 for g in REG}}); continue
                sim = ctx.points(cat); sim = sim[_window(sim, S.ks_window)]
                row[f"ks_{tag}"] = ks_2d(ctx.obs3, sim, ctx.obs3_cdf, 95.0)[0]
                row.update({f"{g}_{tag}": k for g, k in zip(REG, ks_regions(parts, pcdf, sim, R["edges"]))})
            ctx.s.imf_slope = s0
            rows.append(row); n += 1
        pd.DataFrame(rows).to_csv(f, mode="a", header=not os.path.exists(f), index=False)
        print(f"{run} {age}: {len(rows)} cells, {(time.time() - t0) / max(n, 1):.2f} s/cell", flush=True)


def boot(fit, task, ntask):
    O = outdir(fit); R = json.load(open(f"{O}/regions.json")); D = fitdir(fit)
    b = json.load(open(f"{D}/bootstrap_summary.json"))
    S = setup(fit); s0 = S.imf_slope; ctx = context(S)
    run, age, dm, e = int(b["simulation_id"]), float(b["age_gyr"]), float(b["distance_modulus"]), float(b["extinction_ebv"])
    ids = list(range(NBOOT))[task::ntask]
    f = f"{O}/boot_{task}.csv"
    if os.path.exists(f):
        ids = sorted(set(ids) - set(pd.read_csv(f).bootstrap_number))
    full = getattr(ctx, "ast", None); rs_ast = bool(b.get("resample_ast", True)) and full is not None
    _, make = ctx.model(run, age)
    for i in ids:
        row = dict(bootstrap_number=i)
        for tag, ds in DSLOPE.items():
            ctx.s.imf_slope = s0 + ds
            if rs_ast:
                ctx.ast = full
            ref = ctx.points(make(np.random.RandomState(B.REF_SEED + i), dm, e)); ref = ref[_window(ref, S.ks_window)]
            if rs_ast:
                ctx.ast = full.resample(B.AST_SEED + i)
            sim = ctx.points(make(np.random.RandomState(i), dm, e)); sim = sim[_window(sim, S.ks_window)]
            row[f"ks_{tag}"] = ks_2d(ref, sim, rank2d(ref) / len(ref), 95.0)[0]
            parts = split(ref, R["edges"])
            row.update({f"{g}_{tag}": k for g, k in zip(REG, ks_regions(parts, [rank2d(p) / len(p) for p in parts], sim, R["edges"]))})
        ctx.s.imf_slope = s0
        if rs_ast:
            ctx.ast = full
        pd.DataFrame([row]).to_csv(f, mode="a", header=not os.path.exists(f), index=False)
        print(f"boot {i}: " + " ".join(f"{k} {v:.4f}" for k, v in row.items() if k != "bootstrap_number"), flush=True)


# --------------------------------------------------------------------------------------------------------- summary
def strict(y, stat, null):
    """Production's strict rule on any statistic: cut mean + 3 sd of its null, lowest value per (set, age), weight =
    the null's KDE density. Returns the selected rows with column L (unnormalised)."""
    m0, s0 = float(np.mean(null)), float(np.std(null)); K = PL.Kernel(np.asarray(null, float))
    d = y.assign(ks_statistic=stat)
    d = d[d.ks_statistic <= m0 + PL.CUT_K * s0]
    if d.empty:
        return d.assign(L=[])
    d = d.assign(L=K(d.ks_statistic.values))
    d = d[d.L > 0].sort_values(["simulation_id", "age_gyr", "ks_statistic", "distance_modulus", "extinction_ebv"], kind="mergesort")
    return d.drop_duplicates(["simulation_id", "age_gyr"], keep="first")


def describe(w):
    if w is None or len(w) == 0 or w.L.sum() <= 0:
        return dict(txt="nothing passes the cut", a=np.nan)
    p = w.L.values / w.L.sum(); age = w.age_gyr.values
    a = float(np.sum(p * age)); sd = float(np.sqrt(np.sum(p * (age - a) ** 2)))
    o = np.argsort(age, kind="mergesort"); c = np.cumsum(p[o]); q = [float(age[o][min(np.searchsorted(c, v), len(c) - 1)]) for v in (0.16, 0.5, 0.84)]
    mu0 = float(np.sum(p * (w.distance_modulus.values - PL.R * w.extinction_ebv.values))); e = float(np.sum(p * w.extinction_ebv.values))
    return dict(a=a, sd=sd, p=p, w=w, old=float(p[age >= 14.5].sum()),
                txt=f"{a:5.2f} +- {sd:4.2f} Gyr (median {q[1]:5.2f}, 16-84% {q[0]:5.2f}-{q[2]:5.2f}); >= 14.5 Gyr {p[age >= 14.5].sum():4.0%}; "
                    f"mu0 {mu0:.3f}, E {e:.3f}; {w.simulation_id.nunique():3d} sets")


def zstat(t, nb, regs, tag):
    """Z = max over regions of (KS_r - mean_r) / sd_r, with mean/sd from the null at the same slope; for cells (t) and
    for the null draws themselves (nb)."""
    mom = {g: (nb[f"{g}_{tag}"].mean(), nb[f"{g}_{tag}"].std()) for g in regs}
    f = lambda d: np.max(np.column_stack([(d[f"{g}_{tag}"].values - mom[g][0]) / mom[g][1] for g in regs]), axis=1)
    return f(t), f(nb)


def summary(fit):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    O = outdir(fit); D = fitdir(fit); R = json.load(open(f"{O}/regions.json"))
    x = pd.concat([pd.read_csv(f) for f in glob.glob(f"{O}/score_*.csv")], ignore_index=True)
    x = x.drop_duplicates(["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    nb = pd.concat([pd.read_csv(f) for f in glob.glob(f"{O}/boot_*.csv")], ignore_index=True).drop_duplicates("bootstrap_number").sort_values("bootstrap_number")
    prod = pd.read_csv(f"{D}/bootstrap_2d_ks_results.csv").set_index("bootstrap_number").ks_statistic.reindex(nb.bootstrap_number).values
    s0 = R["imf_slope"]; elo, mlo, mhi = bounds(fit)
    ncell = pd.read_csv(f"{O}/cells.csv").groupby(["simulation_id", "age_gyr"]).ngroups
    out = [f"{fit}: rescoring tests 6 (region split) and 7 (mass-function slope); {x.simulation_id.nunique()} sets, "
           f"{x.groupby(['simulation_id', 'age_gyr']).ngroups} of {ncell} (set, age) pairs scored, {len(x)} cells; ages 9.0-17.0 every 0.2",
           f"  checks: max |KS(slope offset 0) - stored| {np.abs(x.ks_0 - x.ks_stored).max():.1e} (cells differing > 1e-6: "
           f"{np.mean(np.abs(x.ks_0 - x.ks_stored) > 1e-6):.2%}); {len(nb)} null draws, max |null(offset 0) - production null| "
           f"{np.nanmax(np.abs(nb.ks_0.values - prod)):.1e}",
           f"  regions (observed TO at F606W {R['v_to']:.2f}): SGB+RGB < {R['edges'][0]:.2f} ({R['n'][0]} stars), turnoff "
           f"{R['edges'][0]:.2f}-{R['edges'][1]:.2f} ({R['n'][1]}), main sequence > {R['edges'][1]:.2f} ({R['n'][2]})",
           f"  slopes: " + " / ".join(f"{s0 + d:+.2f}" for d in DSLOPE.values()) + " (first = production); nulls (mean +- sd): "
           + "; ".join(f"{s0 + d:+.2f}: KS {nb[f'ks_{t}'].mean():.4f} +- {nb[f'ks_{t}'].std():.4f}" for t, d in DSLOPE.items()),
           "  region nulls at the production slope: " + "; ".join(f"{g} {nb[f'{g}_0'].mean():.4f} +- {nb[f'{g}_0'].std():.4f}" for g in REG),
           f"  literature bounds: E68 >= {elo:.4f}, mu0 {mlo:.3f}-{mhi:.3f}"]
    V = {}
    for t, d in DSLOPE.items():
        V[f"7 MF slope {s0 + d:+.2f}" + (" (production)" if d == 0 else "")] = [(x, x[f"ks_{t}"].values, nb[f"ks_{t}"].values)]
    V["7 MF marginal (4 slopes summed)"] = [(x, x[f"ks_{t}"].values, nb[f"ks_{t}"].values) for t in DSLOPE]
    for t, d in DSLOPE.items():
        z, zn = zstat(x, nb, REG, t)
        V[f"6 region split Z, slope {s0 + d:+.2f}"] = [(x, z, zn)]
    V["6+7 region split Z, MF marginal"] = [(x, *zstat(x, nb, REG, t)) for t in DSLOPE]
    for g, lab in zip(REG, ("SGB+RGB only", "turnoff only", "main sequence only")):
        V[f"  diag: {lab} (production slope)"] = [(x, x[f"{g}_0"].values, nb[f"{g}_0"].values)]
    V["  diag: Z without the main sequence (production slope)"] = [(x, *zstat(x, nb, ("rgb", "to"), "0"))]
    V["  diag: Z without the main sequence, MF marginal"] = [(x, *zstat(x, nb, ("rgb", "to"), t)) for t in DSLOPE]
    lit = in_lit(fit, x)
    res = {}
    for blab, bm in (("no bounds", np.ones(len(x), bool)), (f"literature bounds (E68 >= {elo:.3f}, mu0 {mlo:.2f}-{mhi:.2f})", lit)):
        out.append(f"== {blab}")
        for name, comps in V.items():
            ws = [strict(y[bm], st[bm], nl) for y, st, nl in comps]
            ws = [w for w in ws if len(w)]
            if ws:
                w = pd.concat(ws).groupby(["simulation_id", "age_gyr"], as_index=False).agg(
                    L=("L", "sum"), distance_modulus=("distance_modulus", "first"), extinction_ebv=("extinction_ebv", "first"))
            else:
                w = None
            r = describe(w); res[(blab, name)] = r
            out.append(f"   {name:52s} {r['txt']}")
    # the best slope per set (which slope the data prefer), production statistic
    best = x.groupby(["simulation_id"]).apply(lambda g: pd.Series({t: g[f"ks_{t}"].min() for t in DSLOPE}))
    out.append("  per set, the slope with the lowest full KS: " + ", ".join(f"{s0 + DSLOPE[t]:+.2f} {np.mean(best.idxmin(axis=1) == t):.0%}" for t in DSLOPE))
    txt = "\n".join(out); open(f"{HERE}/rescore_{fit}.txt", "w").write(txt + "\n"); print(txt)
    INK, MUTED = "#1a1a1a", "#5f5e5a"
    show = [(f"7 MF slope {s0:+.2f} (production)", "#1a1a1a", "-"), (f"7 MF slope {s0 + 0.5:+.2f}", "#257de0", "-"),
            ("7 MF marginal (4 slopes summed)", "#257de0", "--"), (f"7 MF slope {s0 + 1.2:+.2f}", "#5b2a86", "-"), (f"6 region split Z, slope {s0:+.2f}", "#f47230", "-"),
            ("6+7 region split Z, MF marginal", "#f47230", "--"), ("  diag: Z without the main sequence, MF marginal", "#5b2a86", ":")]
    fig, axs = plt.subplots(1, 2, figsize=(16, 5.8), sharey=True)
    for ax, blab in zip(axs, ("no bounds", [k for k in dict.fromkeys(b for b, _ in res)][1])):
        for name, col, ls in show:
            r = res[(blab, name)]
            if not np.isfinite(r["a"]):
                continue
            h, e = np.histogram(r["w"].age_gyr, bins=np.arange(8.9, 17.2, 0.2), weights=r["p"])
            ax.stairs(h / max(h.max(), 1e-12), e, color=col, ls=ls, lw=2.2, label=f"{name.strip()}: {r['a']:.1f} ± {r['sd']:.1f} Gyr, ≥ 14.5 Gyr {r['old']:.0%}")
        ax.set_yticks([]); ax.set_ylim(0, 1.5); ax.set_xlabel("Age (Gyr)", color=INK); ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.spines[["top", "right", "left"]].set_visible(False); ax.set_title(f"{fit}: {blab}", fontsize=10.5, color=INK, loc="left")
    fig.suptitle(f"{fit}: strict posterior with the mass-function slope as a nuisance (7) and the region-split KS (6)", fontsize=12, color=INK, x=0.01, ha="left")
    fig.subplots_adjust(left=0.02, right=0.99, top=0.88, bottom=0.1, wspace=0.05)
    fig.savefig(f"{HERE}/rescore_{fit}.png", dpi=115, facecolor="white")


if __name__ == "__main__":
    cmd, fit = sys.argv[1], sys.argv[2]
    if cmd == "cells":
        cells(fit)
    elif cmd == "summary":
        summary(fit)
    else:
        {"score": score, "boot": boot}[cmd](fit, int(sys.argv[3]), int(sys.argv[4]))
        # 2026-12-25: 20 of 240 M30_W8 score tasks wrote every cell, then hit "munmap_chunk(): invalid pointer" in the
        # interpreter teardown and hung until the 4 h limit. Every row is already on disk (to_csv per cell), so skip it.
        sys.stdout.flush(); sys.stderr.flush(); os._exit(0)
