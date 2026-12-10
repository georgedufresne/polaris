#!/usr/bin/env python3
"""A5 statistics audit: is the bootstrap null sd the right yardstick for COMPARING cells against one fixed data set?
For a fit KEY: best cells (refined grid) at several ages; each scored one-sample against a K x N sCMD (model noise
removed, CRN seed), on B bootstrap resamples of the OBSERVED fit stars (with replacement).  The sd over resamples of
KS(cell) is the data-side noise of one cell; the sd of KS(cell) - KS(best cell) is the noise of a model COMPARISON.
Also: model-side noise of the comparison with our N-star sCMDs (two-sample, data fixed, 6 seeds, independent seeds per
cell vs common seed).  Compared with the bootstrap null sd used by the strict rule.
    a5_diff_noise.py KEY  -> diff_noise_<KEY>.csv, stdout
"""
import json, os, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from isochronetoolbox.scmd import Setup, context
from isochronetoolbox.scmd.pipeline import _window
from isochronetoolbox.scmd.stats import rank2d
W = os.path.dirname(os.path.abspath(__file__))
import importlib.util
spec = importlib.util.spec_from_file_location("a5s", f"{W}/a5_stats.py"); a5s = importlib.util.module_from_spec(spec); spec.loader.exec_module(a5s)
key = sys.argv[1]
K, B, NS = 20, 40, 6
t0 = time.time()
d = a5s.FITS[key][2]
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S); N = ctx.n_target
obs = ctx.obs3
red = pd.read_csv(f"{W}/red/{key}.csv")
best = red.loc[red.ks.idxmin()]
ages = sorted(set([float(best.age)] + [a for a in (11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0) if a in set(red.age.round(3))]))
cells = red.loc[red[red.age.isin(ages)].groupby("age").ks.idxmin()].sort_values("age")
boot = a5s.boot_ks(key); nsd = boot.std()

def sample(run, age, dm, ebv, n, seed):
    _, make = ctx.model(run, age)
    ctx.n_target = n
    try:
        cat = make(np.random.RandomState(seed), dm, ebv)
    finally:
        ctx.n_target = N
    p = ctx.points(cat); return p[_window(p, S.ks_window)]

rng = np.random.RandomState(12345)
idx = [rng.randint(0, len(obs), len(obs)) for _ in range(B)]
refs = [(obs[i], rank2d(obs[i]) / len(i)) for i in idx]
ref0 = (obs, rank2d(obs) / len(obs))
one, two = {}, {}
for c in cells.itertuples():
    big = sample(int(c.run), float(c.age), float(c.mu), float(c.E), K * N, S.crn_seed)
    f = LinearNDInterpolator(big, rank2d(big) / len(big), fill_value=0)
    one[c.age] = np.array([np.percentile(np.abs(rc - f(r)), 95) for r, rc in refs])
    two[c.age] = []
    for s in range(NS):
        p = sample(int(c.run), float(c.age), float(c.mu), float(c.E), N, 5000 + s)
        g = LinearNDInterpolator(p, rank2d(p) / len(p), fill_value=0)
        two[c.age].append(np.percentile(np.abs(ref0[1] - g(ref0[0])), 95))
    two[c.age] = np.array(two[c.age])
    print(f"age {c.age}: run {c.run} mu {c.mu} E {c.E}  {time.time() - t0:.0f} s", flush=True)
ab = float(best.age)
rows = []
for a in one:
    rows.append({"key": key, "age": a, "ks_grid": float(cells.set_index("age").loc[a, "ks"]),
                 "one_mean_over_data_boot": one[a].mean(), "one_sd_data_boot": one[a].std(ddof=1),
                 "one_diff_vs_best_mean": (one[a] - one[ab]).mean(), "one_diff_vs_best_sd": (one[a] - one[ab]).std(ddof=1),
                 "two_mean_over_seeds": two[a].mean(), "two_sd_seeds": two[a].std(ddof=1),
                 "two_diff_vs_best_sd_same_seed": (two[a] - two[ab]).std(ddof=1), "null_sd": nsd})
o = pd.DataFrame(rows)
o.to_csv(f"{W}/diff_noise_{key}.csv", index=False)
pd.set_option("display.width", 250)
print(o.round(4).to_string(index=False))
print(f"total {time.time() - t0:.0f} s")
