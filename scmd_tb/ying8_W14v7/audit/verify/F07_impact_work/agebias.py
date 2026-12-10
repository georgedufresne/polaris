"""F07 impact: does the CRN selection bias depend on age? For random (run, age) best cells with z < 5
(A5_work/red/<key>.csv), re-score the stored (mu, E) with 3 non-CRN seeds (CRN replayed for the first 8 cells as a
check). Writes agebias_<key>.csv incrementally; stops after ~270 s.   agebias.py KEY FITDIR"""
import json, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from isochronetoolbox.scmd import Setup, context
key, d = sys.argv[1], sys.argv[2]
t0 = time.time()
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S)
boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv", usecols=["ks_statistic"]).ks_statistic.values
m0, s0 = boot.mean(), boot.std()
red = pd.read_csv(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work/red/{key}.csv")
red["z"] = (red.ks - m0) / s0
c = red[red.z < 5].sample(frac=1, random_state=11)
out = f"agebias_{key}.csv"; rows = []
for n, r in enumerate(c.itertuples()):
    _, mk = ctx.model(int(r.run), float(r.age))
    seeds = ([S.crn_seed] if n < 8 else []) + [9100, 9101, 9102]
    for s in seeds:
        k = ctx.stage3(mk(np.random.RandomState(s), r.mu, r.E))["ks_statistic"]
        rows.append(dict(key=key, run=r.run, age=r.age, mu=r.mu, E=r.E, ks_grid=r.ks, z_grid=r.z, seed=s, crn=s == S.crn_seed,
                         ks=k, null_mean=m0, null_sd=s0))
    pd.DataFrame(rows).to_csv(out, index=False)
    if time.time() - t0 > 270: break
print(key, "cells", n + 1, "time", round(time.time() - t0))
