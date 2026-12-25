#!/usr/bin/env python3
"""Is DSEP's 0.69/0.70 Msun EOS-switch brightness step in M. Ying's isochrones as it is in ours? (2026-12-25). For each set and
age: F606W(m) near the switch; step = jump at 0.6905 Msun = [v(0.692) - v(0.689)] minus the smooth slope (straight-line fits
over 0.665-0.685 and 0.695-0.715, averaged) x 0.003; also its depth below the TO. Ying (his Zenodo files) vs W8 (MIST BCs).
    seam_check.py NSETS -> seam_check.txt"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import read_isochrones, read_dsep, select_age, BCTable  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
YING = f"{E8}/iso_ying/M30/{{run}}/ying_cmd.{{run}}"
W8 = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8/iso_m30w1000/{run}/isos/isochrones_example.txt"
bc = BCTable(f"{E8}/inputs/bc/bc_mist_acs_wfc_fehm225.npz")


def step(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    ok = (v > 1.5) & (v < 6.5); vto = v[ok][np.argmin(c[ok])]
    lo, hi = (m >= 0.665) & (m <= 0.6895), (m >= 0.6915) & (m <= 0.715)
    if lo.sum() < 2 or hi.sum() < 2:
        return np.nan, np.nan, int(((m > 0.68) & (m < 0.70)).sum())
    pl, ph = np.polyfit(m[lo], v[lo], 1), np.polyfit(m[hi], v[hi], 1)
    jump = np.polyval(ph, 0.6905) - np.polyval(pl, 0.6905)
    return jump, np.polyval(pl, 0.6905) - vto, int(((m > 0.68) & (m < 0.70)).sum())


rows = []
runs = sorted(int(r) for r in os.listdir(f"{E8}/iso_ying/M30") if r.isdigit())
for r in sorted(np.random.default_rng(2).choice(runs, int(sys.argv[1]) if len(sys.argv) > 1 else 30, replace=False).tolist()):
    yi = read_dsep(YING.format(run=r)); wi = read_isochrones(W8.format(run=r))
    for a in (12.0, 14.0, 16.0):
        try:
            d = select_age(yi, a, True)[1]; jy, dy, ny = step(d.initial_mass.values, d.F606W.values, (d.F606W - d.F814W).values)
            q = select_age(wi, a, True)[1]; ab = bc.absolute(q); jw, dw, nw = step(q.initial_mass.values, ab["F606W"], ab["F606W"] - ab["F814W"])
            rows.append(dict(run=r, age=a, ying_step=jy, ying_depth=dy, ying_npts=ny, w8_step=jw, w8_depth=dw, w8_npts=nw))
        except Exception as e:
            print(r, a, e)
x = pd.DataFrame(rows); x.to_csv(f"{HERE}/seam_check.csv", index=False)
out = [f"M30, {x.run.nunique()} sets: F606W jump at the 0.69/0.70 Msun switch (positive = fainter above the switch), median and 16-84%"]
for a, g in x.groupby("age"):
    f = lambda s: f"{s.median():+.3f} ({s.quantile(.16):+.3f} to {s.quantile(.84):+.3f})"
    out.append(f"  {a:4.1f} Gyr: Ying {f(g.ying_step)} at {g.ying_depth.median():.2f} mag below the TO ({g.ying_npts.median():.0f} points in 0.68-0.70); "
               f"W8 {f(g.w8_step)} at {g.w8_depth.median():.2f} mag ({g.w8_npts.median():.0f} points)")
txt = "\n".join(out); open(f"{HERE}/seam_check.txt", "w").write(txt + "\n"); print(txt)
