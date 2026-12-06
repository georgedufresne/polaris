#!/usr/bin/env python3
"""How many mmag of colour does 0.5 Gyr of age give, for M15 (13.5 -> 14.0 Gyr) and 47 Tuc (12.0 -> 12.5 Gyr), on the W
v7 isochrones of 10 runs each? Same measurements as colour_offsets.py; used to turn a W - DSEP4 offset into an age.
(2026-12-06) Output: logs/age_sensitivity.out"""
import json
import sys
import numpy as np
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
sys.path.insert(0, f"{B}/tuc_final_W14v7/code")
from isochronetoolbox.scmd.model import BCTable, read_isochrones, select_age    # noqa: E402
for cl, fit, a0 in (("m15", "m15_final_W14v7", 13.5), ("47tuc", "tuc_final_W14v7", 12.0)):
    s = json.load(open(f"{B}/{fit}/setup.json")); bc = BCTable(s["bc"])
    d = []
    for r in open(f"{B}/{fit}/runs.txt").read().split()[:10]:
        iso = read_isochrones(s["iso"].format(run=r)); res = []
        for age in (a0, a0 + 0.5):
            _, rows = select_age(iso, age, exact=True)
            m = bc.absolute(rows); v, c = m["F606W"], m["F606W"] - m["F814W"]
            ok = np.isfinite(v) & np.isfinite(c); v, c = v[ok], c[ok]
            ito = int(np.argmin(c)); ms = np.interp(-5.5, -v[:ito + 1], c[:ito + 1])
            up = np.arange(len(v)) > ito; sgb = np.interp(-(v[ito] - 1.0), -v[up], c[up])
            res.append(np.array([ms, c[ito], v[ito], sgb, sgb - ms]))
        d.append(res[1] - res[0])
    d = np.median(np.array(d), axis=0) * 1e3
    print(f"{cl}: +0.5 Gyr at {a0} Gyr (mmag): MS(5.5) {d[0]:+.1f}  TO colour {d[1]:+.1f}  TO M606 {d[2]:+.1f}  "
          f"SGB {d[3]:+.1f}  SGB-MS span {d[4]:+.1f}")
