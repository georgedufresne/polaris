"""F21 verify: 0.001-step E scan (production mu) on the full catalogue vs the truncated (production) obs, at the per-age
best Ying-box cells (12.0, 14.0, 14.5 Gyr) and the whole-grid bootstrap cell (run 10043, 13.2 Gyr). 2 seeds."""
import json, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_work")
from A7_common import setup
from isochronetoolbox.scmd import context
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FULL = f"{B}/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt"
t0 = time.time()
over = json.load(open(f"{B}/m15_final_mc_refined/setup.json"))
st = setup("M15", **over); ct = context(st); cf = context(setup("M15", **{**over, "obs_raw": FULL}))
seeds = [st.crn_seed, 7000]
cells = [(10208, 12.0, 15.57, 0.083), (10043, 13.2, 15.44, 0.054), (10179, 14.0, 15.54, 0.089), (10280, 14.5, 15.55, 0.087)]
rows = []
for run, age, mu, E in [cells[int(i)] for i in sys.argv[1].split(",")]:
    _, mt = ct.model(run, age); _, mf = cf.model(run, age)
    out = []
    for dE in (-0.005, -0.004, -0.003, -0.002, -0.001, 0.0, 0.001):
        e = round(E + dE, 4)
        kt = np.mean([ct.compare(ct.obs3, ct.obs3_cdf, mt(np.random.RandomState(q), mu, e))["ks_statistic"] for q in seeds])
        kf = np.mean([cf.compare(cf.obs3, cf.obs3_cdf, mf(np.random.RandomState(q), mu, e))["ks_statistic"] for q in seeds])
        rows.append(dict(run=run, age=age, mu=mu, E=e, ks_trunc=kt, ks_full=kf)); out.append((e, kt, kf))
    bt = min(out, key=lambda x: x[1]); bf = min(out, key=lambda x: x[2])
    print(f"{age:4.1f} run {run}: trunc min {bt[1]:.5f} @E {bt[0]:.3f} | full min {bf[2]:.5f} @E {bf[0]:.3f}  [{time.time()-t0:.0f}s]", flush=True)
pd.DataFrame(rows).to_csv(f"F21_fineE_{sys.argv[1]}.csv", index=False)
