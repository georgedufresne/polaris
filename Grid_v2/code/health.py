#!/usr/bin/env python3
"""Grid_v2 health report (2026-12-28; the user asked for checks over the first 6 hours).   health.py [--since EPOCH]
Rows finished since --since (default: the 01:37 restart with the core-overshoot ramp): count, rate, how they ended (by
mass), retry use, Monte Carlo check (mc_read), ALPHAC used vs design; queue state by partition; worker-log errors; disk."""
import argparse
import collections
import glob
import json
import os
import subprocess
import time

import numpy as np

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
ap = argparse.ArgumentParser()
ap.add_argument("--since", type=float, default=time.mktime(time.strptime("2026-12-28 01:37", "%Y-%m-%d %H:%M")))
a = ap.parse_args()
c = json.load(open(f"{G}/env/columns.json")); D = np.load(f"{G}/env/design.npy", mmap_mode="r")
im = c.index("mass")
now = time.time()
S = []
for f in glob.glob(f"{G}/status/*/*.txt"):
    try:  # the worker's outage redo moves stale statuses to status_bad/ while this runs
        t = os.path.getmtime(f)
        s = open(f).read().split()
    except FileNotFoundError:
        continue
    d = dict(x.split("=", 1) for x in s[1:] if "=" in x); d["row"] = int(s[0]); d["t"] = t
    S.append(d)
new = [d for d in S if d["t"] >= a.since]
print(f"{time.strftime('%F %T')}: rows with status {len(S)} of 524,288 ({len(S) / 524288:.3%}); since restart {len(new)} "
      f"({len(new) / max((now - a.since) / 3600, 1e-3):.0f}/h); last hour {sum(d['t'] >= now - 3600 for d in S)}")
ends = collections.Counter(d.get("end") for d in new)
print("ends since restart:", dict(ends))
kept = collections.Counter(d.get("kept") for d in new)
print("kept attempt:", dict(kept))
run = [d for d in new if d.get("end") != "skipped_z"]
print(f"Monte Carlo var file read on the kept attempt: {sum(d.get('mc_read') == '1' for d in run)} of {len(run)}")
if run:
    m = np.array([D[d["row"], im] for d in run]); e = np.array([d.get("end") for d in run])
    sec = np.array([float(d.get("seconds", 0)) for d in run])
    print(f"{'mass':>11s} {'n':>5s} {'complete':>8s} {'early':>6s} {'none':>6s} {'min/row':>8s}")
    for lo, hi in [(0.2, 0.6), (0.6, 0.8), (0.8, 1.0), (1.0, 1.2), (1.2, 1.6), (1.6, 2.3)]:
        k = (m >= lo) & (m < hi)
        if k.any():
            print(f"{lo:.1f}-{hi:.1f} Msun {k.sum():5d} {np.isin(e[k], ['tip', 'endage']).mean():8.1%} {np.mean(e[k] == 'early'):6.1%} "
                  f"{np.mean(e[k] == 'none'):6.1%} {sec[k].mean() / 60:8.1f}")
    au = np.array([float(d.get("alphac_used", "nan")) for d in run]); ad = np.array([float(d.get("alphac_design", "nan")) for d in run])
    ok = np.isfinite(au)
    if ok.any():
        print(f"ALPHAC: rows with the ramp recorded {ok.sum()}; overshoot off (used < 0.005) {np.mean(au[ok] < 0.005):.1%}; "
              f"full value {np.mean(np.abs(au[ok] - ad[ok]) < 1e-9):.1%}")
    bad = [d for d in run if d.get("end") in ("early", "none")]
    for d in bad[:8]:
        r = d["row"]
        print(f"  not complete: row {r} M {D[r, im]:.3f} end {d.get('end')} age {d.get('age_gyr')} attempts {d.get('attempts', '')[:140]}")
q = subprocess.run(["squeue", "-u", "f007058", "-h", "-o", "%j|%T|%P|%r|%C"], capture_output=True, text=True).stdout.split("\n")
qc = collections.Counter()
for l in q:
    p = l.split("|")
    if len(p) == 5 and p[0].startswith("lgrid2"):
        qc[(p[0], p[1], p[2], p[3] if p[1] == "PENDING" else "")] += int(p[4])
print("queue (CPUs):", "; ".join(f"{k[0]} {k[1]} {k[2]} {k[3]} {v}".replace("  ", " ") for k, v in sorted(qc.items())))
errs = collections.Counter()
for f in sorted(glob.glob(f"{G}/logs/slurm/lgrid2_f*_*.out"), key=os.path.getmtime)[-600:]:
    try:
        for l in open(f, errors="replace"):
            for key in ("Traceback", "No such file", "Permission denied", "Disk quota", "No space", "syntax error",
                        "Killed", "CANCELLED", "oom", "Bus error"):
                if key in l:
                    errs[key] += 1
    except Exception:
        pass
print("worker-log problems (last 600 logs):", dict(errs) or "none")
du = subprocess.run(["df", "-h", "/dartfs-hpc/scratch"], capture_output=True, text=True).stdout.split("\n")[1].split()
nt = len(glob.glob(f"{G}/tracks/*/m*.gz"))
print(f"scratch: {du[2]} used of {du[1]} ({du[4]}); tracks written: {nt}; work dirs: {len(os.listdir(G + '/work'))}")
