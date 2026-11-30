#!/usr/bin/env python3
"""W v7 minus DSEP4 (Monte Carlo on) isochrone colours in the fit's own photometry (2026-11-30), to see what drives the
M15 W fit to low reddening: for the first 25 runs of each cluster's W fit, at one age, F606W-F814W of the main sequence at
fixed M_F606W (interpolated along the MS below the turn-off), the turn-off (bluest point) colour and M_F606W, and the
subgiant branch colour at the turn-off magnitude - 1 (upper branch). Magnitudes: each fit's own reader and BC table
(setup.json of ../../scmd_tb/{tuc,m15}_final_W14v7). Output: logs/colour_offsets.out."""
import json
import sys

import numpy as np

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
sys.path.insert(0, f"{B}/tuc_final_W14v7/code")
from isochronetoolbox.scmd.model import BCTable, read_isochrones, select_age    # noqa: E402

CASES = [("47tuc", "tuc_final_W14v7", "tuc_final_mc", 12.0, (4.5, 5.5, 6.5)),
         ("m15", "m15_final_W14v7", "m15_final_mc", 13.5, (4.5, 5.5, 6.5))]
for cl, w, d, age, mags in CASES:
    sw, sd = json.load(open(f"{B}/{w}/setup.json")), json.load(open(f"{B}/{d}/setup.json"))
    bc = BCTable(sw["bc"])
    assert sw["bc"] == sd["bc"]
    runs = open(f"{B}/{w}/runs.txt").read().split()[:25]
    out = []
    for r in runs:
        res = []
        for tmpl in (sw["iso"], sd["iso"]):
            _, rows = select_age(read_isochrones(tmpl.format(run=r)), age, exact=True)
            m = bc.absolute(rows)
            v, c = m["F606W"], m["F606W"] - m["F814W"]
            ok = np.isfinite(v) & np.isfinite(c)
            v, c = v[ok], c[ok]
            ito = int(np.argmin(c))
            ms = [np.interp(-x, -v[:ito + 1], c[:ito + 1]) for x in mags]       # MS: v decreasing with index
            up = np.arange(len(v)) > ito
            sgb = np.interp(-(v[ito] - 1.0), -v[up], c[up]) if up.any() else np.nan
            res.append(ms + [c[ito], v[ito], sgb])
        out.append(np.array(res[0]) - np.array(res[1]))
    o = np.array(out)
    lab = [f"MS M606={x}" for x in mags] + ["TO colour", "TO M606", "SGB colour (TO-1 mag)"]
    print(f"{cl}, {age} Gyr, {len(o)} runs: W v7 - DSEP4, median (16-84%) in mmag")
    for k, l in enumerate(lab):
        print(f"  {l:24s} {np.median(o[:, k]) * 1e3:+7.1f}  ({np.percentile(o[:, k], 16) * 1e3:+.1f} to {np.percentile(o[:, k], 84) * 1e3:+.1f})")
