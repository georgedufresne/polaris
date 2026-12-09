#!/usr/bin/env python3
"""How noisy is one KS value? NGC 4147, W fit and Ying-isochrone fit: the 3 best cells at each age (refined grid),
each rescored with 20 different random seeds for the sCMD (the grid used one seed, the CRN seed, for every cell).
Same N stars as the grid (two-sample, as the grid's KS). Writes tests/ks_noise/<fit>_<age>.csv.
    ks_noise_4147.py TASK   (tasks 0-18: W ages 8.0-17.0 by 0.5; 19-39: Ying ages 8.0-16.0 by 0.4)"""
import json, os, sys
E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from isochronetoolbox.scmd import Setup, context
task = int(sys.argv[1])
W_AGES = [round(8.0 + 0.5 * i, 1) for i in range(19)]
Y_AGES = [round(8.0 + 0.4 * i, 1) for i in range(21)]
fit, age = ("NGC4147", W_AGES[task]) if task < 19 else ("NGC4147_yingiso", Y_AGES[task - 19])
V = f"{E}/fits/{fit}_refined"
S = Setup(**{k: v for k, v in json.load(open(f"{V}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S)
g = pd.read_csv(f"{V}/combined_2d_ks_results.csv")
rows = g[np.isclose(g.age_gyr, age)].sort_values("ks_statistic").drop_duplicates("simulation_id").head(3)
out = []
for r in rows.itertuples():
    _, make = ctx.model(int(r.simulation_id), r.age_gyr)
    for s in range(20):
        cat = make(np.random.RandomState(1000 + s), r.distance_modulus, r.extinction_ebv)
        out.append(dict(fit=fit, age=age, simulation_id=int(r.simulation_id), dm=r.distance_modulus, ebv=r.extinction_ebv,
                        ks_grid=r.ks_statistic, seed=1000 + s, ks=ctx.stage3(cat)["ks_statistic"]))
os.makedirs(f"{E}/tests/ks_noise", exist_ok=True)
pd.DataFrame(out).to_csv(f"{E}/tests/ks_noise/{fit}_{age}.csv", index=False)
print(fit, age, len(out), "done")
