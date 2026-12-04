#!/usr/bin/env python3
"""Age limits for the W v7 isochrones, with the rule of ../../scmd_tb/tuc_final_mc/age_limits_tucmc.py: an age block is
usable if it has >= 30 points, reaches the RGB (max log L > 1.5) and starts on the lower main sequence (lowest mass
< 0.6 Msun); the limit is the first unusable age from START (default 8.0 Gyr) up, or TOP + 0.1 if all ages to TOP are usable, so ages
below it pass ``age < limit``.
    age_limits_W.py ISO_TEMPLATE RUNS_FILE OUT_JSON TOP [START]   (START: first grid age, default 8.0)"""
import json
import sys

import numpy as np
import pandas as pd

tmpl, runs_f, out, top = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
start = float(sys.argv[5]) if len(sys.argv) > 5 else 8.0
lim = {}
for r in [int(l) for l in open(runs_f) if l.strip()]:
    a = np.loadtxt(tmpl.format(run=r), comments="#", usecols=(1, 2, 7))
    d = pd.DataFrame({"age": np.round(a[:, 0] / 1e9, 1), "m": a[:, 1], "logL": a[:, 2]})
    g = d.groupby("age").agg(n=("m", "size"), mmin=("m", "min"), lmax=("logL", "max")).reindex(
        np.round(np.arange(start, top + 0.01, 0.1), 1))
    bad = ~((g.n >= 30) & (g.lmax > 1.5) & (g.mmin < 0.6))
    lim[r] = float(g.index[bad.values][0]) if bad.any() else round(top + 0.1, 1)
json.dump({str(k): v for k, v in sorted(lim.items())}, open(out, "w"), indent=0)
v = np.array(list(lim.values()))
print(f"age limits for {len(v)} runs: {np.sum(v > top)} usable to {top} Gyr; lowest {v.min():.1f}; written to {out}")
