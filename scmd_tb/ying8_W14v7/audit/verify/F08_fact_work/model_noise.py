#!/usr/bin/env python3
"""F08 check: does the A5 'difference noise' (data bootstrap, ONE K x N sCMD per cell, CRN seed) omit the
model noise of the K x N sCMD itself?  Score the same cells one-sample against K x N sCMDs made with several
seeds, on the fixed data and on the same 40 data bootstrap resamples as a5_diff_noise.py (RandomState 12345).
    model_noise.py KEY AGE1 AGE2 ...  -> model_noise_<KEY>.csv
"""
import json, os, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from isochronetoolbox.scmd import Setup, context
from isochronetoolbox.scmd.pipeline import _window
from isochronetoolbox.scmd.stats import rank2d
A5 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work"
OUT = os.path.dirname(os.path.abspath(__file__))
import importlib.util
spec = importlib.util.spec_from_file_location("a5s", f"{A5}/a5_stats.py"); a5s = importlib.util.module_from_spec(spec); spec.loader.exec_module(a5s)
key = sys.argv[1]; ages = [float(a) for a in sys.argv[2:]]
K, B = 20, 40
SEEDS = None
t0 = time.time()
d = a5s.FITS[key][2]
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S); N = ctx.n_target; obs = ctx.obs3
SEEDS = [S.crn_seed, 7001, 7002, 7003]
red = pd.read_csv(f"{A5}/red/{key}.csv")
cells = red.loc[red[red.age.isin(ages)].groupby("age").ks.idxmin()].sort_values("age")
def sample(run, age, dm, ebv, n, seed):
    _, make = ctx.model(run, age); ctx.n_target = n
    try: cat = make(np.random.RandomState(seed), dm, ebv)
    finally: ctx.n_target = N
    p = ctx.points(cat); return p[_window(p, S.ks_window)]
rng = np.random.RandomState(12345)
idx = [rng.randint(0, len(obs), len(obs)) for _ in range(B)]
refs = [(obs[i], rank2d(obs[i]) / len(i)) for i in idx] + [(obs, rank2d(obs) / len(obs))]   # last = actual data
rows = []
for c in cells.itertuples():
    for s in SEEDS:
        big = sample(int(c.run), float(c.age), float(c.mu), float(c.E), K * N, s)
        f = LinearNDInterpolator(big, rank2d(big) / len(big), fill_value=0)
        ks = [np.percentile(np.abs(rc - f(r)), 95) for r, rc in refs]
        for b, v in enumerate(ks):
            rows.append(dict(age=c.age, run=c.run, mu=c.mu, E=c.E, seed=s, boot=b if b < B else -1, ks=v))
        print(f"age {c.age} seed {s}: data KS {ks[-1]:.4f}  {time.time()-t0:.0f}s", flush=True)
o = pd.DataFrame(rows); o.to_csv(f"{OUT}/model_noise_{key}.csv", index=False)
data = o[o.boot == -1].pivot(index="seed", columns="age", values="ks")
print("one-sample KS on the actual data, rows = K x N seed:"); print(data.round(4))
print("sd over seeds (model noise of a K x N cell):"); print(data.std(ddof=1).round(4))
a0 = ages[0] if float(cells.loc[cells.ks.idxmin(), "age"]) not in ages else float(cells.loc[cells.ks.idxmin(), "age"])
bt = o[o.boot >= 0]
for a in ages:
    if a == a0: continue
    dd = (data[a] - data[a0])
    # data-bootstrap sd of the difference, per seed (A5's quantity), then averaged
    per = []
    for s in SEEDS:
        x = bt[(bt.seed == s) & (bt.age == a)].sort_values("boot").ks.values - bt[(bt.seed == s) & (bt.age == a0)].sort_values("boot").ks.values
        per.append((x.mean(), x.std(ddof=1)))
    per = np.array(per)
    print(f"KS({a})-KS({a0}): actual data per seed {np.round(dd.values,4)}  mean {dd.mean():.4f} seed-sd {dd.std(ddof=1):.4f} | "
          f"data-boot diff sd per seed {np.round(per[:,1],4)}  total sd ~ {np.sqrt(per[:,1].mean()**2 + dd.std(ddof=1)**2):.4f}")
print(f"total {time.time()-t0:.0f}s")
