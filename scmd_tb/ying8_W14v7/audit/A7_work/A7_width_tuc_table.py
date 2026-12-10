"""47 Tuc: the width test with the original preset's calibrated PSF-mismatch table (pipeline.py:174, sigma per band vs
true F606W: 16.0 0.0074, 17.8 0.0031, 18.2 0.0040, 18.6 0.0049, 18.9 0.0059) instead of a constant sigma, at the per-age
best cells of the DSEP4 fit in the D17 box; E and mu re-scanned by +-0.005 / +-0.02 around the cell (3 seeds)."""
import json, sys, time
import numpy as np
import pandas as pd
from A7_common import setup
from isochronetoolbox.scmd import context
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
TAB = ((16.0, 0.0074), (17.8, 0.0031), (18.2, 0.004), (18.6, 0.0049), (18.9, 0.0059))
ages = [float(a) for a in sys.argv[1].split(",")]
t0 = time.time()
s = setup("47Tuc", **json.load(open(f"{B}/tuc_final_mc_refined/setup.json")))
ctx = context(s)
red = pd.read_csv(f"{B}/ying8_W14v7/audit/A5_work/red/Tuc_D4_noagelim.csv")
seeds = [s.crn_seed, 7001, 7002]
print(f"context {time.time() - t0:.0f} s")
print(" age | run | mu | E | KS prod mean(sd) | KS table mean(sd) at cell | table: best (mu, E) of 5 and KS")
for age in ages:
    r = red[np.isclose(red.age, age)]
    b = r.loc[r.ks.idxmin()]
    run, mu, E = int(b.run), float(b.mu), float(b.E)
    _, make = ctx.model(run, age)
    def ks(m, e, tab):
        ctx.s.extra_sigma_table = tab
        out = np.array([ctx.compare(ctx.obs3, ctx.obs3_cdf, make(np.random.RandomState(q), m, e))["ks_statistic"] for q in seeds])
        ctx.s.extra_sigma_table = ()
        return out
    k0, k1 = ks(mu, E, ()), ks(mu, E, TAB)
    best = (mu, E, k1.mean())
    for dm, de in ((0.0, -0.005), (0.0, 0.005), (-0.02, 0.0), (0.02, 0.0)):
        m2, e2 = round(mu + dm, 3), round(E + de, 4)
        if e2 < 0 or e2 > 0.05 or m2 < 13.15 or m2 > 13.45:
            continue
        kk = ks(m2, e2, TAB).mean()
        if kk < best[2]:
            best = (m2, e2, kk)
    print(f" {age:4.1f} | {run} | {mu:.2f} | {E:.3f} | {k0.mean():.5f}({k0.std():.5f}) | {k1.mean():.5f}({k1.std():.5f}) | "
          f"{best[0]:.2f}, {best[1]:.3f}: {best[2]:.5f}  [{time.time() - t0:.0f} s]", flush=True)
