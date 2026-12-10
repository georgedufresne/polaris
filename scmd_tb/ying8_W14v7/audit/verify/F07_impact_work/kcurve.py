"""Strict posterior age (posterior.py rule on per-(run,age) best cells) vs cut k, for each fit."""
import sys; sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work")
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
from a5_stats import FITS, boot_ks, wmean_sd, RED
ks_ = [1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5]
rows = []
for key in ["Tuc_D4", "Tuc_W", "M15_D4", "M15_W", "M15_W_grid", "M15_yi", "NGC4147_W", "NGC4147_yi", "NGC5053_W", "NGC5466_W", "NGC6362_W", "M55_W", "M30_W"]:
    red = pd.read_csv(f"{RED}/{key}.csv"); b = boot_ks(key); m0, s0 = b.mean(), b.std(); kde = gaussian_kde(b)
    for k in ks_:
        g = red[red.ks <= m0 + k * s0]
        if len(g) == 0: rows.append(dict(key=key, k=k, age=np.nan, sd=np.nan, n_cells=0, n_runs=0)); continue
        w = kde(g.ks.values); a, s = wmean_sd(g.age.values, w)
        rows.append(dict(key=key, k=k, age=round(a, 3), sd=round(s, 3), n_cells=len(g), n_runs=g.run.nunique()))
df = pd.DataFrame(rows); df.to_csv("kcurve.csv", index=False)
print(df.pivot(index="key", columns="k", values="age").to_string())
print(df.pivot(index="key", columns="k", values="n_runs").to_string())
