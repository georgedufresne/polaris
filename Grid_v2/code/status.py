#!/usr/bin/env python3
"""Grid_v2 progress and quality summary (2026-12-28).   status.py [--release] [--lo ROW] [--hi ROW]

Reads status/<block>/<row>.txt (one line per finished row, written by worker.sh) and reports:
  - rows done / claimed / left in [lo, hi];
  - how each track ended: "tip" (DSEP's Monte Carlo stop at the RGB tip / helium ignition: the triple-alpha 1% line),
    "endage" (reached the 21 Gyr age limit), "early" (stopped before either: numerical failure), "none" (no track);
  - which attempt the kept track came from (worker's retry ladder);
  - Monte Carlo check: every attempt must have read its var file (mread prints "Zfinal=");
  - CPU time per row by mass, and the projected CPU-hours for the whole grid.
--release: deletes the claims of rows without a status file whose owner job is no longer in the queue (never the
"reserved_freeeos" claims that hold slow FreeEOS rows for workers with enough time left; cancelled,
timed out or preempted workers), so the rows are run again.
"""
import argparse
import collections
import glob
import json
import os
import re
import subprocess
import time

import numpy as np

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
ap = argparse.ArgumentParser()
ap.add_argument("--release", action="store_true")
ap.add_argument("--lo", type=int, default=0)
ap.add_argument("--hi", type=int, default=524287)
a = ap.parse_args()

cols = json.load(open(f"{G}/env/columns.json"))
D = np.load(f"{G}/env/design.npy", mmap_mode="r")
im, iz, ife = cols.index("mass"), cols.index("Z"), cols.index("FeH")
rows = {}
for f in glob.glob(f"{G}/status/*/*.txt"):
    try:  # the worker's outage redo moves stale statuses to status_bad/ while this runs
        s = open(f).read().split()
    except FileNotFoundError:
        continue
    if not s:
        continue
    r = int(s[0])
    if a.lo <= r <= a.hi:
        rows[r] = dict(kv.split("=", 1) for kv in s[1:] if "=" in kv)
n_all = a.hi - a.lo + 1
print(f"rows {a.lo}-{a.hi}: done {len(rows)} of {n_all} ({len(rows) / n_all:.2%})")

ends = collections.Counter(v.get("end", "?") for v in rows.values())
kept = collections.Counter(v.get("kept", "?") for v in rows.values())
print("track end:", dict(ends))
print("kept attempt:", dict(kept))
mcbad = [r for r, v in rows.items() if v.get("mc_read", "1") != "1"]
print(f"Monte Carlo var file read by every attempt: {'yes' if not mcbad else 'NO for rows ' + str(mcbad[:20])}")
if rows:
    R = np.array(sorted(rows))
    m = D[R, im]
    sec = np.array([float(rows[r].get("seconds", 0)) for r in R])
    end = np.array([rows[r].get("end", "?") for r in R])
    print(f"{'mass':>11s} {'n':>6s} {'tip':>6s} {'endage':>6s} {'early':>6s} {'none':>6s} {'median min':>10s} {'mean min':>9s}")
    for lo, hi in [(0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1.0), (1.0, 1.2), (1.2, 1.6), (1.6, 2.0), (2.0, 2.3)]:
        k = (m >= lo) & (m < hi)
        if k.any():
            print(f"{lo:.1f}-{hi:.1f} Msun {k.sum():6d} " + " ".join(f"{np.mean(end[k] == e):6.1%}" for e in ("tip", "endage", "early", "none"))
                  + f" {np.median(sec[k]) / 60:10.1f} {sec[k].mean() / 60:9.1f}")
    # projection: mean CPU per row in each mass bin x the design's rows in that bin
    Mall = D[:, im]
    edges = np.array([0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0, 2.3])
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (m >= lo) & (m < hi)
        if k.any():
            tot += sec[k].mean() * ((Mall >= lo) & (Mall < hi)).sum()
    print(f"projected CPU for all 524,288 rows: {tot / 3600:,.0f} CPU-h (from {len(R)} rows; "
          f"{tot / 3600 / 1000 / 24:,.1f} days at 1,000 CPUs, {tot / 3600 / 512 / 24:,.1f} at 512)")
    early = [r for r in R if rows[r].get("end") in ("early", "none")]
    if early:
        print("early/none rows (first 15):", " ".join(f"{r}(M{D[r, im]:.2f},Fe{D[r, ife]:+.1f},Z{D[r, iz]:.3f})" for r in early[:15]))

claims = glob.glob(f"{G}/claims/*/*")
open_cl = [c for c in claims if a.lo <= int(os.path.basename(c)) <= a.hi and int(os.path.basename(c)) not in rows]
print(f"open claims (running or stale): {len(open_cl)}")
FE_ROWS = set(int(x) for x in open(f"{G}/env/freeeos_rows.txt"))
if a.release and open_cl:
    q = subprocess.run(["squeue", "-u", "f007058", "-h", "-o", "%A"], capture_output=True, text=True).stdout.split()
    live = set(q)
    nrel = 0
    for c in open_cl:
        try:
            own = open(f"{c}/owner").read().split()[0]
        except Exception:
            own = ""
        b, r = c.split("/")[-2:]
        if own.startswith("reserved"):   # FreeEOS rows held for workers with enough time (worker.sh claim_row; 2026-12-28)
            continue
        if own not in live and not os.path.exists(f"{G}/status/{b}/{r}.txt"):
            if int(r) in FE_ROWS:   # FreeEOS rows go back to reserved (only workers with enough time take them)
                subprocess.run(["rm", "-rf", f"{c}/take"])
                open(f"{c}/owner", "w").write(f"reserved_freeeos {time.strftime('%F %T')} (released from {own})\n")
            else:
                subprocess.run(["rm", "-rf", c])
            nrel += 1
    print(f"released {nrel} stale claims")
