"""Rescore cells listed in a CSV (production CRN seed) with the 47 Tuc preset's extra_sigma_table."""
import json, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_work")
import numpy as np, pandas as pd
from A7_common import setup
from isochronetoolbox.scmd import context
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
TAB = ((16.0, 0.0074), (17.8, 0.0031), (18.2, 0.004), (18.6, 0.0049), (18.9, 0.0059))
inp, out = sys.argv[1], sys.argv[2]
t0 = time.time()
s = setup("47Tuc", **json.load(open(f"{B}/tuc_final_mc_refined/setup.json")))
ctx = context(s)
cells = pd.read_csv(inp); rows = []
for r in cells.itertuples():
    _, make = ctx.model(int(r.simulation_id), float(r.age_gyr))
    ctx.s.extra_sigma_table = TAB
    k = ctx.compare(ctx.obs3, ctx.obs3_cdf, make(np.random.RandomState(s.crn_seed), float(r.distance_modulus), float(r.extinction_ebv)))["ks_statistic"]
    ctx.s.extra_sigma_table = ()
    d = r._asdict(); d.pop('Index'); d['ks_table'] = k; rows.append(d)
    pd.DataFrame(rows).to_csv(out, index=False)
    if time.time() - t0 > 285: break
print(len(rows), f"{time.time()-t0:.0f}s")
