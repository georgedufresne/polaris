#!/usr/bin/env python3
"""A4: why does a (run, age) of a W fit have no grid rows? Read one age block of the W isochrone file (binary search,
as tests/medoid_4147.py w_block), apply the fit's BC table, report NaNs and the F606W range vs the window.
  age_block.py FITDIR RUN AGE [AGE ...]"""
import json, os, sys
import numpy as np, pandas as pd
D = sys.argv[1]; run = int(sys.argv[2]); ages = [float(a) for a in sys.argv[3:]]
sys.path.insert(0, f"{D}/code")
from isochronetoolbox.scmd.model import BCTable
s = json.load(open(f"{D}/setup.json"))
BC = BCTable(s["bc"]); path = s["iso"].format(run=run)
def block(age):
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"):
                break
            hdr += len(line)
        rl = len(line); n = (os.path.getsize(path) - hdr) // rl; t = age * 1e9
        def age_at(i):
            fh.seek(hdr + i * rl); return float(fh.read(rl)[29:57])
        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)): hi = mid
                else: lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        txt = fh.read((b - a) * rl).decode().splitlines()
    if not txt:
        return None
    d = np.loadtxt(txt, usecols=(1, 2, 7, 10, 12))
    return pd.DataFrame({"age": d[:, 0], "initial_mass": d[:, 1], "log_L": d[:, 2], "log_Teff": d[:, 3], "log_g": d[:, 4]})
lo, hi = s["sgb_v"] - s["window_dmag"], s["sgb_v"] + s["window_dmag"]
mu0 = np.mean(s["dm_grid"][:2])
for age in ages:
    r = block(age)
    if r is None:
        print(f"run {run} age {age}: NO ROWS in the isochrone file"); continue
    m = BC.absolute(r)
    V = m["F606W"] + mu0
    nan = ~np.isfinite(V)
    inwin = (V >= lo - s["pad"]) & (V <= hi + s["pad"])
    print(f"run {run} age {age}: {len(r)} points, mass {r.initial_mass.min():.3f}-{r.initial_mass.max():.3f}, logL max {r.log_L.max():.2f}, "
          f"NaN in log_Teff/log_g {int(r.log_Teff.isna().sum() + r.log_g.isna().sum())}, NaN F606W after BC {int(nan.sum())} "
          f"(masses {np.round(r.initial_mass[nan].values[:5], 4)}...), points in window+pad {int(inwin.sum())}; "
          f"V(mu {mu0:.2f}) range {np.nanmin(V):.2f}-{np.nanmax(V):.2f}")
