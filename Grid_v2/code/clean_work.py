#!/usr/bin/env python3
"""Remove dead entries from Grid_v2/work (2026-12-28): cancelled or finished jobs leave their code snapshot (code_<jobid>),
DSEP run folders (r<row>_XXXXXX), attempt outputs (att_<row>_<v>) and attempt logs (run_<row>.<v>.txt) behind.
  - code_<jobid>: removed when <jobid> is not in the queue;
  - everything else: removed when no file in it has changed for MAXAGE minutes (default 60; a live DSEP run writes every
    few seconds, and attempts are capped at 3 h by DSEP_TIMEOUT but keep writing).   clean_work.py [--dry]"""
import os
import shutil
import subprocess
import sys
import time

W = "/dartfs-hpc/scratch/f007058/Grid_v2/work"
MAXAGE = 60 * 60
dry = "--dry" in sys.argv
live = set(subprocess.run(["squeue", "-u", "f007058", "-h", "-o", "%A"], capture_output=True, text=True).stdout.split())
now = time.time(); n = {"code": 0, "other": 0, "kept": 0}


def newest(p):
    if os.path.isfile(p):
        return os.path.getmtime(p)
    t = os.path.getmtime(p)
    for root, _, files in os.walk(p):
        for f in files:
            try:
                t = max(t, os.path.getmtime(os.path.join(root, f)))
            except OSError:
                pass
    return t


for e in os.listdir(W):
    p = os.path.join(W, e)
    try:
        if e.startswith("code_"):
            if e[5:] in live:
                n["kept"] += 1; continue
            kind = "code"
        elif e.startswith(("r", "att_", "run_")):
            if now - newest(p) < MAXAGE:
                n["kept"] += 1; continue
            kind = "other"
        else:
            n["kept"] += 1; continue
        if not dry:
            shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
        n[kind] += 1
    except FileNotFoundError:
        pass
print(f"{'would remove' if dry else 'removed'}: {n['code']} code snapshots of finished jobs, {n['other']} dead run entries; kept {n['kept']}")
