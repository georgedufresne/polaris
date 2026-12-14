#!/usr/bin/env python3
"""T7: what the turnoff/subgiant demand. For one fit, the best cell per (run, age) of the refined table (whole grid, ages
below each run's limit), z = (KS - null mean) / null sd with the fit's own null, merged with the run's var inputs and the
implied distance mu0 = mu - 2.68 E (lit_boxes convention). Writes t7/cells_<FIT>.csv.gz (one row per (run, age)).
  t7_cells.py FIT        FIT in M30_W, M55_W, NGC5466_W (production fits/<CL>_refined), M30_Y, M55_Y (lit refits)"""
import json
import sys

import numpy as np
import pandas as pd

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from hypo_rescore import FITS, read_var                                                # noqa: E402

fit = sys.argv[1]
F = FITS[fit]
lim = {int(k): v for k, v in json.load(open(F["lim"])).items()}
runs = [int(x) for x in open(f"{F['dir']}/runs.txt").read().split()]
best = []
for ch in pd.read_csv(f"{F['dir']}/combined_2d_ks_results.csv", chunksize=3_000_000,
                      usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]):
    ch = ch[ch.simulation_id.isin(runs)]
    ch = ch[ch.age_gyr < ch.simulation_id.map(lim) - 1e-6]
    best.append(ch.loc[ch.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()])
b = pd.concat(best, ignore_index=True)
b = b.loc[b.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()].reset_index(drop=True)
boot = pd.read_csv(f"{F['dir']}/bootstrap_2d_ks_results.csv").ks_statistic.values
m0, s0 = boot.mean(), boot.std()
b["z"] = (b.ks_statistic - m0) / s0
b["mu0"] = b.distance_modulus - 2.68 * b.extinction_ebv
V = pd.DataFrame([dict(simulation_id=r, **read_var(F["var"].format(run=r))) for r in sorted(b.simulation_id.unique())])
b = b.merge(V, on="simulation_id", how="left")
b.attrs = {}
b.to_csv(f"{H}/t7/cells_{fit}.csv.gz", index=False)
json.dump({"fit": fit, "null_mean": m0, "null_sd": s0, "rows": len(b), "runs": int(b.simulation_id.nunique())},
          open(f"{H}/t7/cells_{fit}.json", "w"))
print(fit, len(b), "rows", b.simulation_id.nunique(), "runs; null", round(m0, 5), round(s0, 5))
