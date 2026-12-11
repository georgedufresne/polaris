#!/usr/bin/env python3
"""F22 verify, part 2: exact importance reweighting of each W strict posterior to the prior a W-with-Ying's-Z fit implies
(W label y ~ N(mu+delta, sd) instead of N(mu, sd), delta=log10 1.121), plus run-bootstrap errors (500 resamples of runs)
for the reweighted shift and for the per-run best-age OLS slope. Also prints prior mean/sd/skew/kurtosis of var [Fe/H]."""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
from feh_age_lever import FITS, DELTA, wcol
rng = np.random.default_rng(1)
print(f"{'fit':18s} {'mu_prior':>8s} {'sd':>6s} {'skew':>5s} {'kurt':>5s} {'age ours':>8s} {'age YingZ':>9s} {'shift':>7s} {'boot sd':>7s} {'OLS shift':>9s} {'boot sd':>7s} {'n_w_runs':>8s}")
for name, d, var, vd, pre in FITS:
    pw = f"{d}/{var}/posterior_weights.csv"
    w = wcol(pd.DataFrame(columns=pd.read_csv(pw, nrows=0).columns))
    p = pd.read_csv(pw, usecols=["simulation_id", "age_gyr", "FeH", w]); p = p[p[w] > 0]
    runs = [int(r) for r in open(f"{d}/runs.txt").read().split()]
    feh = {r: float(open(f"{vd}/{pre}{r}").readline().split()[0]) for r in runs if os.path.exists(f"{vd}/{pre}{r}")}
    pf = np.array(list(feh.values())); mu, sd = pf.mean(), pf.std()
    def shift(pp):
        ww = pp[w].values; a = pp.age_gyr.values; x = pp.FeH.values
        r = np.exp(((x - mu) * DELTA - DELTA ** 2 / 2) / sd ** 2)
        m0 = (ww * a).sum() / ww.sum(); m1 = (ww * r * a).sum() / (ww * r).sum()
        return m0, m1
    m0, m1 = shift(p)
    c = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr", "ks_statistic"])
    c = c[c.simulation_id.isin(feh)]
    best = c.loc[c.groupby("simulation_id").ks_statistic.idxmin()]
    bx = best.simulation_id.map(feh).values; ba = best.age_gyr.values
    sl = np.polyfit(bx, ba, 1)[0]
    groups = {k: g for k, g in p.groupby("simulation_id")}
    ids = np.array(runs)
    bs, bo = [], []
    for _ in range(500):
        pick = rng.choice(ids, len(ids))
        parts = [groups[i] for i in pick if i in groups]
        if parts:
            q = pd.concat(parts); a0, a1 = shift(q); bs.append(a1 - a0)
        j = rng.integers(0, len(bx), len(bx)); bo.append(np.polyfit(bx[j], ba[j], 1)[0] * DELTA)
    print(f"{name:18s} {mu:+8.3f} {sd:6.3f} {stats.skew(pf):+5.2f} {stats.kurtosis(pf):+5.2f} {m0:8.2f} {m1:9.2f} {m1-m0:+7.3f} {np.std(bs):7.3f} {sl*DELTA:+9.3f} {np.std(bo):7.3f} {p.simulation_id.nunique():8d}")
