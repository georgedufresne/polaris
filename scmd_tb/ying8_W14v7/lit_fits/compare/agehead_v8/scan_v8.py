#!/usr/bin/env python3
"""Quick per-set look for the age-head v8 test: best 2D KS at each age (11.0-17.0 every 0.4) for one M30 set and one W
variant, with the M30_WVC setup (Ying's colours, production var files, ridge cut, ASTs, binaries, slope -0.8) and only the
isochrones changed. Cells as compare/ymatch/goodmodel.py and trackfix.py: mu 14.56-14.96 (0.04) x E 0-0.06 (0.01), then
mu 0.01 x E 0.002 around the 2 best.
  b7  production W isochrones (emul_W14/gc_v7/iso_m30w1000: interim flow + age head v7)
  h8  interim flow + age head v8 (iso_h8)          e8  W ext + age head v8 (iso_e8)
  h8/e8 read isochrones_bottomfix.txt (fix_bottom.py: bottom-of-MS mass plateau removed; the rows before the
  crash are identical, so finished ages are kept)
    scan_v8.py RUN VARIANT -> scan/<VARIANT>_<RUN>.csv (restartable)"""
import json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
run, v = int(sys.argv[1]), sys.argv[2]
ISO = {"b7": "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt",
       "h8": f"{HERE}/iso_h8/{{run}}/isos/isochrones_bottomfix.txt", "e8": f"{HERE}/iso_e8/{{run}}/isos/isochrones_bottomfix.txt"}[v]
AGES = np.round(np.arange(11.0, 17.01, 0.4), 1)
js = dict(json.load(open(f"{F}/M30_WVC_refined/setup.json")), iso=ISO)
S = Setup(**{k: val for k, val in js.items() if k in Setup.__dataclass_fields__}); ctx = context(S)
os.makedirs(f"{HERE}/scan", exist_ok=True)
outp = f"{HERE}/scan/{v}_{run}.csv"
rec = pd.read_csv(outp).to_dict("records") if os.path.exists(outp) else []
done = {r["age"] for r in rec}
for age in AGES:
    if age in done:
        continue
    t0 = time.time()
    _, make = ctx.model(run, float(age))
    sc = lambda mu, e: ctx.stage3(c)["ks_statistic"] if (c := make(np.random.RandomState(S.crn_seed), float(mu), float(e))) is not None else 9.0
    seen = {(float(mu), float(e)): sc(mu, e) for mu in np.round(np.arange(14.56, 14.961, 0.04), 3) for e in np.round(np.arange(0, 0.0601, 0.01), 4)}
    for (m0, e0), _ in sorted(seen.items(), key=lambda kv: kv[1])[:2]:
        for mu in np.round(np.arange(m0 - 0.02, m0 + 0.0201, 0.01), 3):
            for e in np.round(np.arange(max(0, e0 - 0.004), e0 + 0.00401, 0.002), 4):
                seen.setdefault((float(mu), float(e)), sc(mu, e))
    (bm, be), bk = min(seen.items(), key=lambda kv: kv[1])
    rec.append(dict(run=run, variant=v, age=float(age), ks=bk, mu=bm, E=be))
    pd.DataFrame(rec).to_csv(outp, index=False)
    print(f"{v} {run} {age:4.1f} Gyr: KS {bk:.5f} at mu {bm}, E {be} ({time.time() - t0:.0f}s)", flush=True)
