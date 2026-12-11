#!/usr/bin/env python3
"""F25 verify: combine M. Ying's per-cell M15 output files (read-only) incl. file mtime.
   combine.py <dir under Catherine/M15> <out.csv> [time_limit_s]"""
import os, sys, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15"
src, out = sys.argv[1], sys.argv[2]
tlim = float(sys.argv[3]) if len(sys.argv) > 3 else 270
t0 = time.time(); path = f"{C}/{src}"
names = [n for n in os.listdir(path) if n.startswith("chi2_")]
print(len(names), "files", flush=True)
def read(n):
    if time.time() - t0 > tlim: return None
    try:
        p = f"{path}/{n}"
        with open(p) as fh: L = fh.read().split()
        return [int(L[0]), float(L[1]), float(L[2]), float(L[3]), len(L), int(n.split("_mc")[1]), os.stat(p).st_mtime]
    except Exception as e:
        return ["bad", n]
with ThreadPoolExecutor(32) as ex:
    res = list(ex.map(read, names, chunksize=200))
rows = [r for r in res if r is not None and r[0] != "bad"]
print(f"ok {len(rows)} bad {sum(1 for r in res if r is not None and r[0]=='bad')} skipped {sum(r is None for r in res)} {time.time()-t0:.0f}s")
pd.DataFrame(rows, columns=["age","dm","red","chi2","nfield","mc_num","mtime"]).to_csv(out, index=False)
