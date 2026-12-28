#!/usr/bin/env python3
"""Grid_v2 output check (2026-12-28): every finished row (status file, end != skipped_z) must have its three track files
in tracks/<blk>/ (m<mc>.gz MESA history, iso_m<mc>.gz iso, trk_m<mc>.gz classic track), a non-zero line count and
mc_read=1. Rows that fail are listed; with --requeue their status file is moved to status_bad/<blk>/ and the claim
released, so a worker's sweep pass redoes them (the old clean_work.py deleted attempts of rows running past 60 min).
   check_tracks.py [--requeue]"""
import glob
import os
import shutil
import sys

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
bad = []
n = 0
for f in glob.glob(f"{G}/status/*/*.txt"):
    s = open(f).read().split()
    d = dict(x.split("=", 1) for x in s[1:] if "=" in x)
    if d.get("end") == "skipped_z":
        continue
    n += 1
    row = int(s[0]); b = f"{row // 1024:03d}"; mc = d.get("mc")
    miss = [k for k in (f"m{mc}.gz", f"iso_m{mc}.gz", f"trk_m{mc}.gz") if not os.path.exists(f"{G}/tracks/{b}/{k}")]
    why = []
    if d.get("kept") not in (None, "none") and miss:
        why.append("missing " + ",".join(miss))
    if d.get("lines") == "0" and d.get("kept") not in (None, "none"):
        why.append("lines=0")
    if d.get("mc_read") != "1" and d.get("kept") not in (None, "none"):
        why.append("mc_read=" + str(d.get("mc_read")))
    if why:
        bad.append((row, b, f, "; ".join(why)))
print(f"finished rows checked {n}; bad {len(bad)}")
for row, b, f, w in sorted(bad)[:40]:
    print(f"  row {row}: {w}")
if "--requeue" in sys.argv:
    for row, b, f, w in bad:
        os.makedirs(f"{G}/status_bad/{b}", exist_ok=True)
        shutil.move(f, f"{G}/status_bad/{b}/{row}.txt")
        shutil.rmtree(f"{G}/claims/{b}/{row}", ignore_errors=True)
    print(f"requeued {len(bad)} rows (status moved to status_bad/)")
