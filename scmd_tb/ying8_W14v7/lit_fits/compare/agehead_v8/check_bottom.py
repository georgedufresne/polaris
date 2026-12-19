#!/usr/bin/env python3
"""Check the fixed v8 isochrones (fix_bottom.py) as the pipeline reads them (read_isochrones): for every set in
runs_ok.txt and variant h8/e8, 91 age blocks, all values finite, and in every block the two lowest masses differ (so
the sCMD's extrapolation below the lowest mass has a non-zero first step). Exit 1 on any failure.
    check_bottom.py            -> one summary line (+ the failures)"""
import os, sys
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import read_isochrones  # noqa: E402
H = os.path.dirname(os.path.abspath(__file__))
bad, n = [], 0
for v in ("h8", "e8"):
    for r in open(f"{H}/runs_ok.txt").read().split():
        f = f"{H}/iso_{v}/{r}/isos/isochrones_bottomfix.txt"
        if not os.path.exists(f):
            bad.append(f"{v} {r}: missing"); continue
        d = read_isochrones(f); n += 1
        if not np.isfinite(d.select_dtypes("number").values).all():
            bad.append(f"{v} {r}: non-finite values")
        ages = np.unique(d["isochrone_age_yr"])
        if len(ages) != 91:
            bad.append(f"{v} {r}: {len(ages)} ages")
        for a in ages:
            m = np.sort(d.loc[d["isochrone_age_yr"] == a, "initial_mass"].values)
            if len(m) < 2 or m[1] <= m[0]:
                bad.append(f"{v} {r} {a / 1e9:.1f} Gyr: lowest two masses equal")
print(f"check_bottom: {n} fixed files read, {len(bad)} problems" + ("" if bad else " (91 ages each, finite, lowest mass step > 0)"))
for b in bad[:20]:
    print("  ", b)
sys.exit(1 if bad else 0)
