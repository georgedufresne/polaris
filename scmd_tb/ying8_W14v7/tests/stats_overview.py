#!/usr/bin/env python3
"""Statistics overview of one cluster's fits (default NGC 4147: W and Ying's isochrones in our pipeline), from the refined
grids and bootstrap nulls on disk. No new fitting. Panels:
  a  KS of every (run, age) cell (its best mu, E) vs the bootstrap null; null mean, 1/2/3 sigma; one-sample null if any
  b  runs passing at each age (best cell of the run at that age <= null mean + k sigma, k = 1, 2, 3)
  c  KS at each age: the minimum over runs and the 1st / 10th percentile of the runs, vs the null band
  d  posterior age (mean +- sd) against the cut (k sigma) for null-density weights and for uniform weights
  e  cumulative strict-posterior weight against KS: which fits carry the weight
  f, g  cells passing 3 sigma in age vs distance modulus, coloured by KS
  h  mixing length and [Fe/H] of the weighted cells against age (what the fit trades for age)
    stats_overview.py [FIT_A FIT_B ...] [--out NAME]   (fit = folder under fits/, without _refined)"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
args = [a for a in sys.argv[1:] if not a.startswith("--")]
FITS = args or ["NGC4147", "NGC4147_yingiso"]
OUTN = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else "stats_overview_4147"
VAR = {"NGC4147": ("ngc4147", "-182"), "M55": ("m55", "-190"), "NGC5053": ("ngc5053", "-225"),
       "NGC5466": ("ngc5466", "-200"), "NGC6362": ("ngc6362", "-108"), "M30": ("m30", "-231")}
COL = ["#2a6fdb", "#d9622b", "#2e9e5b", "#8a4fbf"]


def label(f):
    return f.replace("_yingiso", ": Ying's isochrones").replace("NGC4147", "NGC 4147") + ("" if "yingiso" in f else ": W v1.4")


def load(fit):
    V = f"{E}/fits/{fit}_refined"
    base = fit.replace("_yingiso", "")
    lim = {int(k): v for k, v in json.load(open(f"{E}/fits/{fit}/age_limits.json")).items()}
    g = pd.read_csv(f"{V}/combined_2d_ks_results.csv")
    g = g[g.age_gyr < g.simulation_id.map(lim) - 1e-6]
    cell = g.loc[g.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()].copy()
    null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values
    k, t = VAR[base]
    var = {}
    for r in cell.simulation_id.unique():
        v = [float(l.split()[0]) for l in open(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/{k}_1000/var/varfeh{t}.{r}") if l.strip()]
        var[r] = (v[0], v[3])
    cell["FeH"] = cell.simulation_id.map(lambda r: var[r][0])
    cell["cmix"] = cell.simulation_id.map(lambda r: var[r][1])
    S = json.load(open(f"{V}/setup.json"))
    return dict(cell=cell, null=null, m=null.mean(), s=null.std(), kde=gaussian_kde(null, bw_method="scott"), setup=S)


def weights(d, k, how="density"):
    cut = d["m"] + k * d["s"]
    c = d["cell"][d["cell"].ks_statistic <= cut]
    w = d["kde"](c.ks_statistic.values) if how == "density" else np.ones(len(c))
    return c, w / w.sum() if len(c) else w


def wstat(c, w, col="age_gyr"):
    m = np.sum(w * c[col]); return m, np.sqrt(np.sum(w * (c[col] - m) ** 2))


import matplotlib                                    # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                      # noqa: E402

D = {f: load(f) for f in FITS}
fig, ax = plt.subplots(2, 4, figsize=(24, 11))
ax = ax.ravel()
summary = []
one = sorted(glob.glob(f"{E}/tests/onesample/null_*.csv"))
for i, (f, d) in enumerate(D.items()):
    c, col = d["cell"], COL[i]
    lab = label(f)
    # a
    bins = np.linspace(0, 0.08, 161)
    ax[0].hist(c.ks_statistic, bins, density=True, histtype="step", color=col, lw=1.8, label=f"{lab}: (run, age) cells")
    ax[0].hist(d["null"], bins, density=True, histtype="stepfilled", color=col, alpha=0.18,
               label=f"its bootstrap null {d['m']:.4f} ± {d['s']:.4f}")
    for kk, ls in ((1, ":"), (2, "-."), (3, "--")):
        ax[0].axvline(d["m"] + kk * d["s"], color=col, ls=ls, lw=1)
    # b
    ages = np.sort(c.age_gyr.unique())
    for kk, ls in ((1, ":"), (2, "-."), (3, "-")):
        cut = d["m"] + kk * d["s"]
        n = c[c.ks_statistic <= cut].groupby("age_gyr").simulation_id.nunique().reindex(ages, fill_value=0)
        ax[1].plot(ages, n.values, color=col, ls=ls, lw=1.6, label=f"{lab}, ≤ {kk}σ" if kk == 3 or i == 0 else None)
    # c
    g = c.groupby("age_gyr").ks_statistic
    ax[2].plot(ages, g.min().reindex(ages), color=col, lw=2, label=f"{lab}: best run")
    ax[2].plot(ages, g.quantile(0.01).reindex(ages), color=col, lw=1, ls="--", label="1st / 10th percentile of runs" if i == 0 else None)
    ax[2].plot(ages, g.quantile(0.10).reindex(ages), color=col, lw=1, ls=":")
    ax[2].axhspan(d["m"] - d["s"], d["m"] + 3 * d["s"], color=col, alpha=0.08)
    ax[2].axhline(d["m"] + 3 * d["s"], color=col, lw=0.8, ls="--")
    # d
    ks_ = np.arange(0.5, 3.01, 0.25)
    for how, ls, mk in (("density", "-", "o"), ("uniform", "--", "s")):
        st = [wstat(*weights(d, kk, how)) for kk in ks_]
        mu = np.array([s[0] for s in st]); sd = np.array([s[1] for s in st])
        ax[3].errorbar(ks_ + (0.03 if how == "uniform" else 0) + 0.06 * i, mu, sd, color=col, ls=ls, marker=mk, ms=4,
                       capsize=2, label=f"{lab}, {'null-density' if how == 'density' else 'uniform'} weights")
    # e
    cc, w = weights(d, 3)
    o = np.argsort(cc.ks_statistic.values)
    ax[4].plot(cc.ks_statistic.values[o], np.cumsum(w[o]), color=col, lw=2, label=lab)
    ax[4].axvline(c.ks_statistic.min(), color=col, lw=0.8, ls=":")
    # f, g
    a = ax[5 + i] if i < 2 else None
    if a is not None:
        p = c[c.ks_statistic <= d["m"] + 3 * d["s"]].sort_values("ks_statistic", ascending=False)
        sc = a.scatter(p.age_gyr, p.distance_modulus + np.random.RandomState(0).uniform(-0.004, 0.004, len(p)),
                       c=p.ks_statistic, s=5, cmap="viridis_r", vmin=c.ks_statistic.min(), vmax=d["m"] + 3 * d["s"])
        fig.colorbar(sc, ax=a, label="KS")
        a.set_title(f"{lab}: cells ≤ 3σ ({len(p)}) in age vs μ", fontsize=11)
        a.set_xlabel("age (Gyr)"); a.set_ylabel("distance modulus")
    # h
    cc, w = weights(d, 3)
    bya = pd.DataFrame({"age": cc.age_gyr.round(0), "w": w, "cmix": cc.cmix, "feh": cc.FeH})
    gg = bya.groupby("age").apply(lambda t: pd.Series({"cmix": np.average(t.cmix, weights=t.w), "feh": np.average(t.feh, weights=t.w), "w": t.w.sum()}))
    gg = gg[gg.w > 0.005]
    ax[7].plot(gg.index, gg.cmix, color=col, marker="o", lw=1.8, label=f"{lab}: mixing length")
    ax7b = ax[7].twinx() if i == 0 else ax7b
    ax7b.plot(gg.index, gg.feh, color=col, marker="s", lw=1.2, ls="--", label=f"{lab}: [Fe/H]")
    # numbers
    st3 = wstat(*weights(d, 3)); st1 = wstat(*weights(d, 1))
    summary.append(f"{lab}: {c.simulation_id.nunique()} runs, {len(c)} (run, age) cells; null {d['m']:.4f} ± {d['s']:.4f}; "
                   f"best {c.ks_statistic.min():.4f}; cells ≤ 3σ {np.mean(c.ks_statistic <= d['m'] + 3 * d['s']):.1%}, "
                   f"runs with a cell ≤ 3σ {c[c.ks_statistic <= d['m'] + 3 * d['s']].simulation_id.nunique()}, ≤ 1σ "
                   f"{c[c.ks_statistic <= d['m'] + d['s']].simulation_id.nunique()}; age 3σ {st3[0]:.2f} ± {st3[1]:.2f}, 1σ {st1[0]:.2f} ± {st1[1]:.2f}")
if one:
    n1 = pd.concat(pd.read_csv(x) for x in one)
    ax[0].hist(n1.ks_onesample, bins, density=True, histtype="step", color="k", lw=1.2, ls="--",
               label=f"one-sample null (W best cell vs 20x sCMD) {n1.ks_onesample.mean():.4f} ± {n1.ks_onesample.std():.4f}")
ax[0].set_xlim(0, 0.06); ax[0].set_yscale("log"); ax[0].set_ylim(0.5, None)
ax[0].set_xlabel("2D KS"); ax[0].set_ylabel("density"); ax[0].legend(fontsize=7.5)
ax[0].set_title("a. KS of all (run, age) cells vs the bootstrap null (dotted / dash-dot / dashed: 1, 2, 3σ)", fontsize=10)
YING = {"NGC4147": 12.48, "NGC5053": 13.14, "NGC5466": 11.82, "M55": 12.22, "M30": 12.57, "NGC6362": 11.61}   # Table 7, 2D KS
yb = FITS[0].replace("_yingiso", "")
if yb in YING:
    ax[1].axvline(YING[yb], color="k", ls=":", lw=1.8, label=f"Ying 2025 reported age, {YING[yb]} Gyr")
ax[1].set_xlabel("age (Gyr)"); ax[1].set_ylabel("runs with a cell under the cut"); ax[1].legend(fontsize=8)
ax[1].set_title("b. runs passing at each age (dotted 1σ, dash-dot 2σ, solid 3σ)", fontsize=10)
ax[2].set_xlabel("age (Gyr)"); ax[2].set_ylabel("KS"); ax[2].set_ylim(0, 0.06); ax[2].legend(fontsize=8)
ax[2].set_title("c. KS at each age: best run, 1st and 10th percentile of runs; band = null mean −1σ to +3σ", fontsize=10)
ax[3].set_xlabel("cut (null mean + kσ)"); ax[3].set_ylabel("posterior age (Gyr)"); ax[3].legend(fontsize=7.5)
ax[3].set_title("d. posterior age vs the cut", fontsize=10)
ax[4].set_xlabel("KS"); ax[4].set_ylabel("cumulative strict-posterior weight"); ax[4].legend(fontsize=8)
ax[4].set_title("e. which fits carry the weight (dotted: best fit)", fontsize=10)
ax[7].set_xlabel("age (Gyr)"); ax[7].set_ylabel("weighted mean mixing length (solid)"); ax7b.set_ylabel("weighted mean [Fe/H] (dashed)")
ax[7].set_title("h. what the weighted fits trade against age", fontsize=10); ax[7].legend(fontsize=7.5, loc="upper left")
fig.tight_layout()
fig.savefig(f"{E}/tests/{OUTN}.png", dpi=105)
open(f"{E}/tests/{OUTN}.txt", "w").write("\n".join(summary) + "\n")
print("\n".join(summary)); print(f"{E}/tests/{OUTN}.png")
