"""F21 verify: full-catalogue KS at the per-age best production cells (M15 DSEP4, Ying box), with a local mu/E
re-optimisation wider than A7's +-0.002 (A7 found the best at its lower E edge every time). 2 seeds (CRN seed + 7000)."""
import json, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A7_work")
from A7_common import setup
from isochronetoolbox.scmd import context
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FULL = f"{B}/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt"
t0 = time.time()
over = json.load(open(f"{B}/m15_final_mc_refined/setup.json"))
s_f = setup("M15", **{**over, "obs_raw": FULL}); cf = context(s_f)
s_t = setup("M15", **over); ct = context(s_t)
print(f"n_target trunc {ct.n_target} full {cf.n_target} [{time.time()-t0:.0f}s]", flush=True)
red = pd.read_csv(f"{B}/ying8_W14v7/audit/A5_work/red/M15_D4.csv")
seeds = [s_f.crn_seed, 7000]
rows = []
for age in [float(a) for a in sys.argv[1].split(",")]:
    r = red[np.isclose(red.age, age)]; b = r.loc[r.ks.idxmin()]
    run, mu, E = int(b.run), float(b.mu), float(b.E)
    _, mk_f = cf.model(run, age); _, mk_t = ct.model(run, age)
    kt = np.mean([ct.compare(ct.obs3, ct.obs3_cdf, mk_t(np.random.RandomState(q), mu, E))["ks_statistic"] for q in seeds])
    best = None
    for dmu in (-0.02, 0.0, 0.02):
        for dE in (-0.006, -0.004, -0.002):
            k = np.mean([cf.compare(cf.obs3, cf.obs3_cdf, mk_f(np.random.RandomState(q), mu + dmu, E + dE))["ks_statistic"] for q in seeds])
            rows.append(dict(age=age, run=run, mu=mu + dmu, E=round(E + dE, 4), ks_full=k, ks_trunc_prod=kt))
            if best is None or k < best[0]: best = (k, mu + dmu, E + dE)
    print(f"{age:4.1f} run {run} prod mu {mu:.2f} E {E:.3f}: trunc {kt:.5f}; full best {best[0]:.5f} at mu {best[1]:.2f} E {best[2]:.3f} [{time.time()-t0:.0f}s]", flush=True)
pd.DataFrame(rows).to_csv(f"F21_full_local_{sys.argv[1].replace(',','_')}.csv", index=False)
