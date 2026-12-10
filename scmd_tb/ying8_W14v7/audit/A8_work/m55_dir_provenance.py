#!/usr/bin/env python3
"""Which of M. Ying's M55 output directories produced M55/utile/M55_2dks_chi2.csv (the file that reproduces his Table 7
M55 numbers) and M55_chi2_2dks_wide_range.csv? Reads 400 random per-cell files from each outchi2* directory and
compares (dm, red, KS) with the CSV rows of the same (age, run); also prints file mtimes of the sample.
    m55_dir_provenance.py > m55_dir_provenance.txt"""
import os
import random
import time

import pandas as pd

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M55"
csvs = {k: pd.read_csv(f"{C}/utile/{k}").set_index(["mc_num", "age"]) for k in
        ("M55_2dks_chi2.csv", "M55_chi2_2dks_wide_range.csv")}
random.seed(1)
for d in ("outchi2", "outchi2_narrow_range", "outchi2_ZPCR", "outchi2_old"):
    p = f"{C}/{d}"
    names = os.listdir(p)
    samp = random.sample(names, min(400, len(names)))
    match = {k: 0 for k in csvs}
    found = {k: 0 for k in csvs}
    mt = []
    for n in samp:
        L = open(f"{p}/{n}").read().split()
        age, dm, red, ks, mc = int(L[0]), float(L[1]), float(L[2]), float(L[3]), int(n[-5:])
        mt.append(os.stat(f"{p}/{n}").st_mtime)
        for k, c in csvs.items():
            if (mc, age) in c.index:
                found[k] += 1
                r = c.loc[(mc, age)]
                match[k] += abs(r.chi2 - ks) < 1e-12 and abs(r.dm - dm) < 1e-9
    mt = sorted(mt)
    print(f"{d}: {len(names)} files; sample {len(samp)}; mtime {time.strftime('%Y-%m-%d', time.localtime(mt[0]))} .. "
          f"{time.strftime('%Y-%m-%d', time.localtime(mt[-1]))}; " +
          "; ".join(f"{k}: {match[k]}/{found[k]} identical" for k in csvs))
