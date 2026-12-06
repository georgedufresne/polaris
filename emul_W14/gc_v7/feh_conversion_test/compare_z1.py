#!/usr/bin/env python3
"""feh_conversion_test: how much does the [Fe/H] conversion (z-factor 1.121, W [Fe/H] lower by ~0.05 dex) move W's M15
isochrones in the fit's photometry, compared with 0.5 Gyr of age? Same measurements and BC table as ../colour_offsets.py.
  conv - noconv at 13.5 Gyr  vs  conv(14.0) - conv(13.5)
Output: compare_z1.txt."""
import json
import sys
import numpy as np
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
F = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/feh_conversion_test"
sys.path.insert(0, f"{B}/tuc_final_W14v7/code")
from isochronetoolbox.scmd.model import BCTable, read_isochrones, select_age    # noqa: E402

s = json.load(open(f"{B}/m15_final_W14v7_1000/setup.json"))
bc = BCTable(s["bc"])
mags = (4.5, 5.5, 6.5)


def meas(path, age):
    _, rows = select_age(read_isochrones(path), age, exact=True)
    m = bc.absolute(rows)
    v, c = m["F606W"], m["F606W"] - m["F814W"]
    ok = np.isfinite(v) & np.isfinite(c); v, c = v[ok], c[ok]
    ito = int(np.argmin(c))
    ms = [np.interp(-x, -v[:ito + 1], c[:ito + 1]) for x in mags]
    up = np.arange(len(v)) > ito
    sgb = np.interp(-(v[ito] - 1.0), -v[up], c[up]) if up.any() else np.nan
    return np.array(ms + [c[ito], v[ito], sgb])


dz, da = [], []
for r in open(f"{F}/runs.txt").read().split():
    conv = s["iso"].format(run=r)
    noconv = f"{F}/iso_z1/{r}/isos/isochrones_example.txt"
    try:
        dz.append(meas(conv, 13.5) - meas(noconv, 13.5))
        da.append(meas(conv, 14.0) - meas(conv, 13.5))
    except FileNotFoundError as e:
        print("missing", e); continue
dz, da = np.array(dz), np.array(da)
lab = [f"MS colour M606={x}" for x in mags] + ["TO colour", "TO M606", "SGB colour (TO-1 mag)"]
print(f"M15 W v7, {len(dz)} runs, mmag (median, 16-84%)")
print(f"{'':24s} {'conv - no conv (13.5 Gyr)':>30s} {'14.0 - 13.5 Gyr (conv)':>28s}")
for k, l in enumerate(lab):
    print(f"  {l:22s} {np.median(dz[:, k]) * 1e3:+8.1f} ({np.percentile(dz[:, k], 16) * 1e3:+.1f}..{np.percentile(dz[:, k], 84) * 1e3:+.1f})"
          f"   {np.median(da[:, k]) * 1e3:+8.1f} ({np.percentile(da[:, k], 16) * 1e3:+.1f}..{np.percentile(da[:, k], 84) * 1e3:+.1f})")
# MS-to-SGB colour span: the quantity colour_offsets found W-vs-DSEP4 differs in
span = lambda d: d[:, 5] - d[:, 1]
print(f"  SGB - MS(5.5) span      {np.median(span(dz)) * 1e3:+8.1f}                   {np.median(span(da)) * 1e3:+8.1f}")
