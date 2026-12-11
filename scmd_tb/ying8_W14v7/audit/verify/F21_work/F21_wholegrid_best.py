"""F21 verify: whole-grid best cell of the M15 DSEP4 fit (bootstrap cell: run 10043, 13.2 Gyr, mu 15.44, E 0.054),
truncated vs full catalogue, local E re-optimisation, 2 seeds."""
import json, sys, time
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_work")
from A7_common import setup
from isochronetoolbox.scmd import context
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FULL = f"{B}/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt"
over = json.load(open(f"{B}/m15_final_mc_refined/setup.json"))
ct = context(setup("M15", **over)); cf = context(setup("M15", **{**over, "obs_raw": FULL}))
seeds = [over.get("crn_seed", 0), 7000]
run, age, mu, E = 10043, 13.2, 15.44, 0.054
_, mt = ct.model(run, age); _, mf = cf.model(run, age)
kt = np.mean([ct.compare(ct.obs3, ct.obs3_cdf, mt(np.random.RandomState(q), mu, E))["ks_statistic"] for q in seeds])
print(f"trunc {kt:.5f}")
for dE in (-0.004, -0.002, 0.0):
    k = np.mean([cf.compare(cf.obs3, cf.obs3_cdf, mf(np.random.RandomState(q), mu, E + dE))["ks_statistic"] for q in seeds])
    print(f"full E {E+dE:.3f}: {k:.5f}", flush=True)
