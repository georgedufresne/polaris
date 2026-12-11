"""Gaussian-in-difference weights on the K x N re-scored top runs (topruns_*.csv): weight share per age and weighted
mean age, for sigma = comparison noise (A5 diff_noise + F08 fact model_noise).  Crude: only the sampled ages."""
import glob, numpy as np, pandas as pd
o = pd.concat([pd.read_csv(f) for f in glob.glob("topruns_*.csv") + glob.glob("old/topruns_NGC5466_W.csv")]).drop_duplicates(["key", "age", "run"])
o.to_csv("kxn_all.csv", index=False)
for key, g in o.groupby("key"):
    print("==", key, "cells", len(g))
    for s in (0.001, 0.0015, 0.002, 0.003, 0.004):
        w = np.exp(-0.5 * ((g.ks_kxn - g.ks_kxn.min()) / s) ** 2)
        share = (w.groupby(g.age).sum() / w.sum()).round(3)
        m = np.sum(w * g.age) / w.sum(); sd = np.sqrt(np.sum(w * (g.age - m) ** 2) / w.sum())
        print(f"  sigma {s}: mean {m:.2f} sd {sd:.2f} | share {share.to_dict()}")
