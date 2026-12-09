#!/usr/bin/env python3
"""NGC 4147 (W v7 fit): our pipeline with the model's sampling noise removed, as in M. Ying's 2D KS (his sCMDs have
4,000,000 draws; ours as many stars as the data, so our grid KS and our bootstrap null are two-sample). One change: the
synthetic CMD the data (or a stand-in) is compared with has K x N stars (N = observed fit stars) instead of N. Everything
else is fits/NGC4147_refined/setup.json (ridge cut on every sCMD, joint AST errors, CRN seed, 95th-percentile KS).

Tasks (Slurm array):
  age tasks (0 .. len(AGES)-1): at one age, the M best cells of the refined grid (distinct runs, by our KS) rescored as
    KS(data, K x N sCMD of the cell);
  null tasks (the rest): realisations i of the best cell as stand-in data (N stars, RandomState(REF_SEED + i)), scored
    against one K x N sCMD of the best cell (one-sample null), and, as a control, against an N-star sCMD
    (RandomState(i); our usual two-sample null without the AST resample).
Writes tests/onesample/age_<age>.csv and null_<task>.csv.
    onesample_check.py TASK"""
import json
import os
import sys
import time

E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np                                                         # noqa: E402
import pandas as pd                                                        # noqa: E402
from scipy.interpolate import LinearNDInterpolator                         # noqa: E402
from isochronetoolbox.scmd import Setup, context                           # noqa: E402
from isochronetoolbox.scmd.pipeline import _window                         # noqa: E402
from isochronetoolbox.scmd.stats import rank2d                             # noqa: E402

K, M = 20, 20
AGES = [round(8.0 + 0.5 * i, 1) for i in range(19)]          # 8.0 .. 17.0
NNULL, NULL_TASKS = 500, 10
REF_SEED = 2_000_000
V = f"{E}/fits/NGC4147_refined"
OUT = f"{E}/tests/onesample"
os.makedirs(OUT, exist_ok=True)
task = int(sys.argv[1])
S = Setup(**{k: v for k, v in json.load(open(f"{V}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S)
N = ctx.n_target
lim = {int(k): v for k, v in json.load(open(f"{E}/fits/NGC4147/age_limits.json")).items()}
g = pd.read_csv(f"{V}/combined_2d_ks_results.csv")
g = g[g.age_gyr < g.simulation_id.map(lim) - 1e-6]


def sample(run, age, dm, ebv, n, seed):
    """Points (colour, F606W) in the KS window of an n-star sCMD of the cell."""
    _, make = ctx.model(run, age)
    ctx.n_target = n
    try:
        cat = make(np.random.RandomState(seed), dm, ebv)
    finally:
        ctx.n_target = N
    p = ctx.points(cat)
    return p[_window(p, S.ks_window)]


def ks_against(model_pts):
    """KS(ref, model) for many refs against one model: the model's ECDF interpolator built once."""
    f = LinearNDInterpolator(model_pts, rank2d(model_pts) / len(model_pts), fill_value=0)

    def ks(ref):
        d = np.abs(rank2d(ref) / len(ref) - f(ref))
        return float(np.percentile(d, S.ks_percentile))
    return ks


t0 = time.time()
if task < len(AGES):
    age = AGES[task]
    rows = g[np.isclose(g.age_gyr, age)].sort_values("ks_statistic").drop_duplicates("simulation_id").head(M)
    out = []
    for r in rows.itertuples():
        big = sample(int(r.simulation_id), r.age_gyr, r.distance_modulus, r.extinction_ebv, K * N, S.crn_seed)
        ks1 = ks_against(big)(ctx.obs3)
        out.append(dict(age=age, simulation_id=int(r.simulation_id), dm=r.distance_modulus, ebv=r.extinction_ebv,
                        ks_grid=r.ks_statistic, ks_onesample=ks1, n_model=len(big)))
        print(f"{age} run {int(r.simulation_id)} mu {r.distance_modulus:.3f} E {r.extinction_ebv:.3f}: grid KS "
              f"{r.ks_statistic:.4f}, one-sample KS {ks1:.4f} ({len(big)} model stars) {time.time() - t0:.0f} s", flush=True)
    pd.DataFrame(out).to_csv(f"{OUT}/age_{age}.csv", index=False)
else:
    k = task - len(AGES)
    b = g.loc[g.ks_statistic.idxmin()]
    run, age, dm, ebv = int(b.simulation_id), b.age_gyr, b.distance_modulus, b.extinction_ebv
    big = sample(run, age, dm, ebv, K * N, S.crn_seed)
    ks1 = ks_against(big)
    out = []
    for i in range(k, NNULL, NULL_TASKS):
        ref = sample(run, age, dm, ebv, N, REF_SEED + i)
        small = sample(run, age, dm, ebv, N, i)
        out.append(dict(i=i, ks_onesample=ks1(ref), ks_twosample=ks_against(small)(ref)))
    pd.DataFrame(out).to_csv(f"{OUT}/null_{k}.csv", index=False)
    print(f"null task {k}: best cell run {run} {age} Gyr mu {dm:.3f} E {ebv:.3f}; {len(out)} realisations, "
          f"{time.time() - t0:.0f} s", flush=True)
