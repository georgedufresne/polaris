#!/usr/bin/env python3
"""F08 check: refit (mu, E) on the K x N (one-sample, CRN seed) surface around the grid's best cell of an age,
on the actual data.  Does refitting shrink KS(age) - KS(best age)?   refit_check.py KEY AGE DMU DE NMU NE"""
import json, os, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from isochronetoolbox.scmd import Setup, context
from isochronetoolbox.scmd.pipeline import _window
from isochronetoolbox.scmd.stats import rank2d
A5 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work"
import importlib.util
spec = importlib.util.spec_from_file_location("a5s", f"{A5}/a5_stats.py"); a5s = importlib.util.module_from_spec(spec); spec.loader.exec_module(a5s)
key, age, dmu, de, nmu, ne = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
t0 = time.time(); K = 20
d = a5s.FITS[key][2]
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S); N = ctx.n_target; obs = ctx.obs3; oc = rank2d(obs) / len(obs)
red = pd.read_csv(f"{A5}/red/{key}.csv")
c = red.loc[red[red.age == age].ks.idxmin()]
_, make = ctx.model(int(c.run), age)
out = []
for i in range(-(nmu // 2), nmu // 2 + 1):
    for j in range(-(ne // 2), ne // 2 + 1):
        mu, E = c.mu + i * dmu, max(0.0, c.E + j * de)
        ctx.n_target = K * N
        cat = make(np.random.RandomState(S.crn_seed), mu, E); ctx.n_target = N
        p = ctx.points(cat); p = p[_window(p, S.ks_window)]
        f = LinearNDInterpolator(p, rank2d(p) / len(p), fill_value=0)
        ks = np.percentile(np.abs(oc - f(obs)), 95)
        out.append(dict(age=age, run=int(c.run), mu=round(mu, 4), E=round(E, 4), ks=ks)); print(out[-1], f"{time.time()-t0:.0f}s", flush=True)
o = pd.DataFrame(out); o.to_csv(f"refit_{key}_{age}.csv", index=False)
print("grid cell", c.mu, c.E, "K x N KS at grid cell", o[(o.mu == round(c.mu, 4)) & (o.E == round(c.E, 4))].ks.values, "min", o.ks.min(), o.loc[o.ks.idxmin()].to_dict())
