#!/usr/bin/env python3
"""A4 audit: effect of zp_mag_frac (F606W share of the colour zero-point map) on the 2D KS of fixed cells.
For each zp_mag_frac the context (ridge cut, zp map, observed fit stars, AST windows) is rebuilt from the fit's setup.json
with only zp_mag_frac changed; cells = best refined cell overall and best cells at ages best-2 and best+2 Gyr (within the
grid), seeds RandomState(crn_seed + k), k = 0 = production draw. Read-only; writes OUT.csv only.
  zp_impact.py FITDIR(refined) AGE_LIMITS 'FRACS_JSON' NSEED OUT.csv"""
import json, os, sys, time
import numpy as np, pandas as pd
FIT, LIM, FR, NSEED, OUT = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
sys.path.insert(0, os.path.join(FIT, "code"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/../A1_scripts")
from isochronetoolbox.scmd import Setup, context                     # noqa: E402
from isochronetoolbox.scmd.model import ISO_COLUMNS                  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window                   # noqa: E402
from isochronetoolbox.scmd.stats import ks_2d                        # noqa: E402
base = {k: v for k, v in json.load(open(os.path.join(FIT, "setup.json"))).items() if k in Setup.__dataclass_fields__}
lim = {int(k): float(v) for k, v in json.load(open(LIM)).items()}
t = pd.read_csv(f"{FIT}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
t = t[t.age_gyr < t.simulation_id.map(lim) - 1e-6]
b = t.loc[t.ks_statistic.idxmin()]
cells = [(int(b.simulation_id), float(b.age_gyr), float(b.distance_modulus), float(b.extinction_ebv))]
pa = t.loc[t.groupby("age_gyr").ks_statistic.idxmin()].set_index("age_gyr")
for da in (-2.0, 2.0):
    a = round(b.age_gyr + da, 1)
    if a in pa.index:
        r = pa.loc[a]; cells.append((int(r.simulation_id), a, float(r.distance_modulus), float(r.extinction_ebv)))
exec(open(os.path.dirname(os.path.abspath(__file__)) + "/_block.py").read())
rows = []
for fr in FR:
    s = dict(base); s["zp_mag_frac"] = float(fr)
    t0 = time.time(); C = context(Setup(**s)); S = C.s
    for run, age, mu, e in cells:
        if S.iso_format == "mist" and os.path.getsize(S.iso.format(run=run)) > 60e6:
            C._iso = {run: block(S.iso.format(run=run), age)}
        make = C.model(run, age)[1]
        for k in range(NSEED):
            cat = make(np.random.RandomState(S.crn_seed + k), mu, e)
            p = C.points(cat)
            rows.append((fr, run, age, mu, e, k, ks_2d(C.obs3, p[_window(p, S.ks_window)], C.obs3_cdf, S.ks_percentile)[0], len(C.obs3)))
    print(f"zp_mag_frac {fr}: n_obs {len(C.obs3)} {time.time()-t0:.0f} s", flush=True)
r = pd.DataFrame(rows, columns=["frac", "run", "age", "mu", "evi", "seed", "ks", "nobs"])
r.to_csv(OUT, index=False)
g = r.groupby(["frac", "run", "age", "mu", "evi"]).ks.agg(["mean", "std"]).reset_index()
g0 = r[r.seed == 0].set_index(["frac", "run", "age", "mu", "evi"]).ks.rename("ks_seed0")
print(g.join(g0, on=["frac", "run", "age", "mu", "evi"]).to_string(index=False, float_format=lambda v: f"{v:.5f}"))
print("production KS of these cells:", [round(float(t[(t.simulation_id == c[0]) & (abs(t.age_gyr - c[1]) < 1e-6) & (abs(t.distance_modulus - c[2]) < 1e-6) & (abs(t.extinction_ebv - c[3]) < 1e-6)].ks_statistic.min()), 5) for c in cells])
