#!/usr/bin/env python3
"""A5 statistics audit, small login-node test (NGC 4147, W fit): does the KS percentile (95 = ours, 99 = Ying's code,
100 = the maximum his paper describes) or the sample design (two-sample N vs N = ours; one-sample against a 20 N
model sCMD, close to Ying's 4,000,000-point sCMDs) change how strongly the 2D KS separates ages, in units of the
null's sd?  Read-only on the fit; uses the fit's own setup and code.

Cells: the refined grid's best (run, mu, E) at a few ages (red/NGC4147_W.csv).  For each cell: KS(data, N-star sCMD)
over SEEDS seeds (two-sample, seed-averaged) and KS(data, 20 N sCMD) (one-sample), at q = 95, 99, 100.
Null at the overall best cell: NNULL stand-in data sets (N stars, RandomState(2e6 + i)) against an N-star sCMD
(RandomState(i); two-sample, no AST resample: at N = 4203 the resample changes nothing, tests/onesample control) and
against one 20 N sCMD (one-sample).
    a5_percentile_test.py  -> percentile_test.csv, percentile_null.csv, percentile_test.log
"""
import json
import os
import sys
import time

W = os.path.dirname(os.path.abspath(__file__))
E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np                                                         # noqa: E402
import pandas as pd                                                        # noqa: E402
from scipy.interpolate import LinearNDInterpolator                         # noqa: E402
from isochronetoolbox.scmd import Setup, context                           # noqa: E402
from isochronetoolbox.scmd.pipeline import _window                         # noqa: E402
from isochronetoolbox.scmd.stats import rank2d                             # noqa: E402

AGES = [11.0, 12.1, 14.0, 16.0, 17.0]
SEEDS, NNULL, K = 6, 100, 20
QS = (95.0, 99.0, 100.0)
t0 = time.time()
S = Setup(**{k: v for k, v in json.load(open(f"{E}/fits/NGC4147_refined/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S)
N = ctx.n_target
obs, obs_cdf = ctx.obs3, ctx.obs3_cdf
print(f"context {time.time() - t0:.0f} s; N fit stars {N}, observed in KS window {len(obs)}", flush=True)
red = pd.read_csv(f"{W}/red/NGC4147_W.csv")
cells = red.loc[red[red.age.isin(AGES)].groupby("age").ks.idxmin()].sort_values("age")


def sample(run, age, dm, ebv, n, seed):
    _, make = ctx.model(run, age)
    ctx.n_target = n
    try:
        cat = make(np.random.RandomState(seed), dm, ebv)
    finally:
        ctx.n_target = N
    p = ctx.points(cat)
    return p[_window(p, S.ks_window)]


def dvec(ref, ref_cdf, model):
    f = LinearNDInterpolator(model, rank2d(model) / len(model), fill_value=0)
    v = f(ref)
    return np.abs(ref_cdf - v), float(np.mean(v == 0))


rows = []
for c in cells.itertuples():
    run, age, dm, ebv = int(c.run), float(c.age), float(c.mu), float(c.E)
    t1 = time.time()
    r = {"run": run, "age": age, "mu": dm, "E": ebv, "ks_grid": float(c.ks)}
    two = {q: [] for q in QS}
    outside = []
    for s in range(SEEDS):
        d, out = dvec(obs, obs_cdf, sample(run, age, dm, ebv, N, 1000 + s))
        outside.append(out)
        for q in QS:
            two[q].append(np.percentile(d, q))
    big = sample(run, age, dm, ebv, K * N, S.crn_seed)
    d1, out1 = dvec(obs, obs_cdf, big)
    for q in QS:
        r[f"two_q{q:.0f}_mean"], r[f"two_q{q:.0f}_sd"] = float(np.mean(two[q])), float(np.std(two[q], ddof=1))
        r[f"one_q{q:.0f}"] = float(np.percentile(d1, q))
    r["frac_obs_outside_hull_two"], r["frac_obs_outside_hull_one"] = float(np.mean(outside)), out1
    rows.append(r)
    print(f"age {age}: run {run} mu {dm:.2f} E {ebv:.3f} grid {c.ks:.4f}; two-sample q95 {r['two_q95_mean']:.4f} "
          f"q99 {r['two_q99_mean']:.4f} max {r['two_q100_mean']:.4f}; one-sample {r['one_q95']:.4f} {r['one_q99']:.4f} "
          f"{r['one_q100']:.4f}; obs outside sCMD hull {np.mean(outside):.4f}; {time.time() - t1:.0f} s", flush=True)
pd.DataFrame(rows).to_csv(f"{W}/percentile_test.csv", index=False)

b = red.loc[red.ks.idxmin()]
run, age, dm, ebv = int(b.run), float(b.age), float(b.mu), float(b.E)
big = sample(run, age, dm, ebv, K * N, S.crn_seed)
fbig = LinearNDInterpolator(big, rank2d(big) / len(big), fill_value=0)
null = []
for i in range(NNULL):
    ref = sample(run, age, dm, ebv, N, 2_000_000 + i)
    rc = rank2d(ref) / len(ref)
    d2, _ = dvec(ref, rc, sample(run, age, dm, ebv, N, i))
    d1 = np.abs(rc - fbig(ref))
    null.append({"i": i, **{f"two_q{q:.0f}": float(np.percentile(d2, q)) for q in QS},
                 **{f"one_q{q:.0f}": float(np.percentile(d1, q)) for q in QS}})
null = pd.DataFrame(null)
null.to_csv(f"{W}/percentile_null.csv", index=False)
print(f"null at run {run} {age} Gyr mu {dm} E {ebv}: {NNULL} realisations, {time.time() - t0:.0f} s total", flush=True)
res = pd.DataFrame(rows).set_index("age")
for design in ("two", "one"):
    for q in QS:
        col = f"{design}_q{q:.0f}"
        m, s = null[col].mean(), null[col].std(ddof=0)
        v = res[f"{col}_mean"] if design == "two" else res[col]
        z = (v - m) / s
        print(f"{design}-sample q{q:.0f}: null {m:.4f} +- {s:.4f}; z by age " + " ".join(f"{a}:{zz:+.2f}" for a, zz in z.items())
              + f"; contrast 16 Gyr - 12.1 Gyr {z.loc[16.0] - z.loc[12.1]:+.2f} sd, 11 Gyr - 12.1 Gyr {z.loc[11.0] - z.loc[12.1]:+.2f} sd")
