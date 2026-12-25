#!/usr/bin/env python3
"""Where in the CMD does W8's old fit beat its young fit? (2026-12-25; user: "it could be that the emulators' isochrones at
15-17 are actually really excellent and superior ... really deep effort and research into this").
Sets: M30_W8 sets whose best old cell (>= 15 Gyr) passes the 3-sd cut and beats their best young cell (11.5-13.5 Gyr) by
the most; for each, both cells are re-drawn with the frozen production code (crn) and the 2D KS's per-star discrepancy
d_i = |ECDF_obs - ECDF_sim| at every observed star is kept (the KS is the 95th percentile of d). The same for M30_yingiso's
best young cell of the same set (his isochrones, the young fit that works). Summaries per CMD region (F606W bins relative to
the observed TO 18.53, split into blue/red of the observed ridge): mean d, and where the stars with d above each model's own
95th percentile sit (the ones that set the KS). Also the observed - model star counts (Hess residual, in sigma) per region.
    why_old_map.py NSETS -> why_old_map.txt, why_old_map.png, why_old_map.csv"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
from isochronetoolbox.scmd.stats import ks_2d  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
C = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
CUT, VTO = 0.02275, 18.532
VB = np.array([16.0, 17.0, 17.6, 18.03, 18.3, 18.53, 18.8, 19.13, 19.5, 20.0])


def setup(f):
    js = json.load(open(f"{LF}/{f}/setup.json")); return Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})


def table(f):
    x = pd.read_csv(f"{LF}/{f}/combined_2d_ks_results.csv", usecols=C)
    L = {int(k): v for k, v in json.load(open(f"{LF}/{f}/age_limits.json")).items()}
    return x[x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6]


def draw(ctx, S, r):
    _, make = ctx.model(int(r.simulation_id), float(r.age_gyr))
    cat = make(np.random.RandomState(S.crn_seed), float(r.distance_modulus), float(r.extinction_ebv))
    sim = ctx.points(cat); sim = sim[_window(sim, S.ks_window)]
    ks, d = ks_2d(ctx.obs3, sim, ctx.obs3_cdf, 95.0)
    return ks, d, sim


def main(n):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    w8, yi = table("M30_W8_refined"), table("M30_yingiso_refined")
    y = w8[w8.age_gyr.between(11.5, 13.5)].sort_values("ks_statistic").groupby("simulation_id").head(1).set_index("simulation_id")
    o = w8[w8.age_gyr >= 15].sort_values("ks_statistic").groupby("simulation_id").head(1).set_index("simulation_id")
    g = yi[yi.age_gyr.between(11.0, 13.5)].sort_values("ks_statistic").groupby("simulation_id").head(1).set_index("simulation_id")
    both = o.join(y, lsuffix="_o", rsuffix="_y", how="inner").join(g.add_suffix("_g"), how="inner")
    both = both[both.ks_statistic_o <= CUT].assign(gap=lambda d: d.ks_statistic_y - d.ks_statistic_o).sort_values("gap", ascending=False).head(n)
    Sw, Sy = setup("M30_W8_refined"), setup("M30_yingiso_refined"); cw, cy = context(Sw), context(Sy)
    obs = cw.obs3; v, c = obs[:, 1], obs[:, 0]
    ridge = np.interp(v, *zip(*sorted((np.median(v[(v >= a) & (v < a + 0.1)]), np.median(c[(v >= a) & (v < a + 0.1)]))
                                      for a in np.arange(16.0, 20.0, 0.1))))
    red = c > ridge
    D = {"W8 old": [], "W8 young": [], "Ying young": []}; H = {k: [] for k in D}; rows = []
    for run, b in both.iterrows():
        for lab, ctx, S, sfx in (("W8 old", cw, Sw, "_o"), ("W8 young", cw, Sw, "_y"), ("Ying young", cy, Sy, "_g")):
            r = pd.Series({"simulation_id": run, "age_gyr": b["age_gyr" + sfx], "distance_modulus": b["distance_modulus" + sfx],
                           "extinction_ebv": b["extinction_ebv" + sfx]})
            ks, d, sim = draw(ctx, S, r)
            D[lab].append(d)
            ho, _ = np.histogram(v, VB); hs, _ = np.histogram(sim[:, 1], VB); hs = hs * len(v) / len(sim)
            H[lab].append((ho - hs) / np.sqrt(np.maximum(hs, 1)))
            rows.append(dict(run=run, model=lab, age=r.age_gyr, mu=r.distance_modulus, E=r.extinction_ebv, ks_stored=b["ks_statistic" + sfx], ks=ks))
    pd.DataFrame(rows).to_csv(f"{HERE}/why_old_map.csv", index=False)
    R = pd.DataFrame(rows)
    out = [f"M30: {len(both)} W8 sets where the best old cell (>= 15 Gyr) passes the cut and beats the best young (11.5-13.5) by the most "
           f"(median gap {both.gap.median():.4f} = {both.gap.median() / 0.00384:.1f} null sd); Ying young = M30_yingiso's best 11.0-13.5 cell of the same set",
           "  " + "; ".join(f"{m}: KS median {g.ks.median():.4f}, age {g.age.median():.1f}, mu606 {g.mu.median():.2f}, E {g.E.median():.3f}" for m, g in R.groupby("model", sort=False)),
           f"  region rows: F606W bin (TO = {VTO}); stars; mean d x 1000 per model; share of each model's top-5% d stars; (obs - model)/sqrt(model) counts"]
    hdr = f"  {'F606W':13s} {'n':>5s} | " + " ".join(f"{k:>10s}" for k in D) + " | " + " ".join(f"top5 {k:>10s}" for k in D) + " | " + " ".join(f"res {k:>10s}" for k in D)
    out.append(hdr)
    Dm = {k: np.mean(np.vstack(vv), axis=0) for k, vv in D.items()}
    top = {k: np.mean([dd >= np.percentile(dd, 95) for dd in vv], axis=0) for k, vv in D.items()}
    Hm = {k: np.mean(np.vstack(vv), axis=0) for k, vv in H.items()}
    for i in range(len(VB) - 1):
        m = (v >= VB[i]) & (v < VB[i + 1])
        out.append(f"  {VB[i]:5.2f}-{VB[i + 1]:5.2f}   {m.sum():5d} | " + " ".join(f"{1000 * Dm[k][m].mean():10.1f}" for k in D) + " | "
                   + " ".join(f"{top[k][m].sum() / top[k].sum():15.0%}" for k in D) + " | " + " ".join(f"{Hm[k][i]:+14.1f}" for k in D))
    for side, msk in (("blue of ridge", ~red), ("red of ridge", red)):
        out.append(f"  {side:13s}   {msk.sum():5d} | " + " ".join(f"{1000 * Dm[k][msk].mean():10.1f}" for k in D) + " | "
                   + " ".join(f"{top[k][msk].sum() / top[k].sum():15.0%}" for k in D))
    txt = "\n".join(out); open(f"{HERE}/why_old_map.txt", "w").write(txt + "\n"); print(txt)
    fig, axs = plt.subplots(1, 3, figsize=(16, 6.5), sharey=True)
    lim = np.percentile(np.abs(Dm["W8 young"] - Dm["W8 old"]), 99)
    for ax, (a, bb, t) in zip(axs, (("W8 young", "W8 old", "W8: d(young) - d(old)  (red: old fits better)"),
                                     ("Ying young", "W8 old", "d(Ying young) - d(W8 old)"),
                                     ("W8 young", "Ying young", "d(W8 young) - d(Ying young)  (red: Ying fits better)"))):
        sc = ax.scatter(c, v, c=Dm[a] - Dm[bb], s=2, cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.set_title(t, fontsize=10, loc="left"); ax.set_xlabel("F606W - F814W"); ax.set_xlim(0.35, 1.0)
    axs[0].invert_yaxis(); axs[0].set_ylabel("F606W"); fig.colorbar(sc, ax=axs, shrink=0.8, label="difference in |ECDF_obs - ECDF_sim|")
    fig.suptitle(f"M30: where the 2D KS discrepancy sits, mean over {len(both)} sets (observed stars coloured)", x=0.01, ha="left")
    fig.savefig(f"{HERE}/why_old_map.png", dpi=110, facecolor="white")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 30)
