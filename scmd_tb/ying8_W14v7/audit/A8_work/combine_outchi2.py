#!/usr/bin/env python3
"""Combine M. Ying's per-(run, age) 2D-KS output files (Catherine/<CL>/<outdir>/chi2_a<age>_mc<run>: age, dm, red, KS)
into one CSV, as his utile*/combine_files.py does, with a thread pool (read-only). Stops after a time limit and writes
what it has (column 'complete' in the log says whether all files were read).
    combine_outchi2.py <CL>/<outdir> <out.csv> [time_limit_s] [skip_csv]
(skip_csv: a CSV already written for the same directory; its (age, mc_num) files are not read again)."""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
src, out = sys.argv[1], sys.argv[2]
tlim = float(sys.argv[3]) if len(sys.argv) > 3 else 270
t0 = time.time()
path = f"{C}/{src}"
names = os.listdir(path)
if len(sys.argv) > 4:
    done = pd.read_csv(sys.argv[4])
    have = {f"chi2_a{a:05d}_mc{m}" for a, m in zip(done.age, done.mc_num)}
    names = [n for n in names if n not in have]
print(f"{len(names)} files listed in {time.time() - t0:.0f}s", flush=True)


def read(n):
    if time.time() - t0 > tlim:
        return None
    try:
        with open(f"{path}/{n}") as fh:
            L = fh.read().split()
        return [int(L[0]), float(L[1]), float(L[2]), float(L[3]), int(n[-5:])]
    except Exception:
        return ["bad", n]


with ThreadPoolExecutor(32) as ex:
    res = list(ex.map(read, names, chunksize=200))
rows = [r for r in res if r is not None and r[0] != "bad"]
bad = [r[1] for r in res if r is not None and r[0] == "bad"]
pd.DataFrame(rows, columns=["age", "dm", "red", "chi2", "mc_num"]).to_csv(out, index=False)
print(f"read {len(rows)} ok, {len(bad)} unreadable, {sum(r is None for r in res)} skipped (time limit); "
      f"complete={sum(r is None for r in res) == 0}; {time.time() - t0:.0f}s", flush=True)
