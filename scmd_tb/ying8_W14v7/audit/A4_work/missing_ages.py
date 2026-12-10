#!/usr/bin/env python3
"""A4: (run, age) pairs with no rows in a refined table (runs in runs.txt, ages below the run's limit); are they also missing
from the base grid table (combined_2d_ks_results.csv of the base dir) and from units/<run>/*.ks.csv? Age histogram.
  missing_ages.py REFINED BASE LIMITS"""
import json, sys, glob, os
import numpy as np, pandas as pd
V, O, LIM = sys.argv[1:4]
s = json.load(open(f"{V}/setup.json")); ages = np.round(np.array(s["ages"]), 1)
lim = {int(k): float(v) for k, v in json.load(open(LIM)).items()}
runs = [int(x) for x in open(f"{V}/runs.txt").read().split()]
t = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr"])
have = set(zip(t.simulation_id.astype(int), np.round(t.age_gyr, 1)))
g = pd.read_csv(f"{O}/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr"])
have_g = set(zip(g.simulation_id.astype(int), np.round(g.age_gyr, 1)))
exp = [(r, a) for r in runs for a in ages if a < lim.get(r, 99) - 1e-6]
miss = [p for p in exp if p not in have]
print(f"{os.path.basename(V)}: expected (run, age) {len(exp)}, missing {len(miss)} ({100*len(miss)/len(exp):.2f}%), runs affected "
      f"{len(set(r for r, _ in miss))}; missing also in base grid table: {sum(p in have_g for p in miss) == 0 and 'all' or str(len(miss)-sum(p in have_g for p in miss))+' of '+str(len(miss))}")
if miss:
    a = np.array([x for _, x in miss])
    h = np.histogram(a, bins=[8, 10, 12, 13, 14, 15, 16, 17.05])
    print("  missing by age bin:", dict(zip([f"{h[1][i]:.0f}-{h[1][i+1]:.0f}" for i in range(len(h[0]))], h[0].tolist())))
    # do the unit files have stage-2 rows (kde) for the missing pairs? check first 5
    for r, aa in miss[:4]:
        fs = glob.glob(f"{O}/units/{r}/*")
        print(f"  e.g. run {r} age {aa}: unit files {[os.path.basename(f) for f in fs][:8]}")
    json.dump([[int(r), float(x)] for r, x in miss], open(f"missing_{os.path.basename(V)}.json", "w"))
