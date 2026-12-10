"""M15: does the truncated obs_raw bias the 2D-KS age valley?  At the per-age best cell of a production fit (A5 reduction,
inside the fit's box), KS of production-setting sCMDs against the truncated observed fit stars (production) and against
the full-catalogue fit stars (context rebuilt with obs_raw = full ACS catalogue: ridge, zp map, radial distribution, star
count all follow), mean over seeds; E re-optimised +-0.002 for the full catalogue.
    A7_m15_full_valley.py KEY [NSEED] [AGES]"""
import json, sys, time
import numpy as np
import pandas as pd
from A7_common import setup
from isochronetoolbox.scmd import context

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FULL = f"{B}/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt"
FD = {"M15_D4": f"{B}/m15_final_mc_refined", "M15_yi": f"{B}/m15_final_yingiso_refined", "M15_W": f"{B}/m15_final_W14v7_1000_refined"}
RED = f"{B}/ying8_W14v7/audit/A5_work/red"
key = sys.argv[1]
nseed = int(sys.argv[2]) if len(sys.argv) > 2 else 3
ages = [float(a) for a in sys.argv[3].split(",")] if len(sys.argv) > 3 else None
t0 = time.time()
over = json.load(open(f"{FD[key]}/setup.json"))
s_t = setup("M15", **over)
s_f = setup("M15", **{**over, "obs_raw": FULL})
ct, cf = context(s_t), context(s_f)
print(f"{key}: n_target truncated {ct.n_target}, full {cf.n_target}; contexts {time.time() - t0:.0f} s", flush=True)
red = pd.read_csv(f"{RED}/{key}.csv")
if ages is None:
    ages = [a for a in np.arange(11.0, 15.01, 0.5) if np.isclose(red.age, a).any()]
seeds = [s_t.crn_seed] + [7000 + k for k in range(nseed - 1)]
rows = []
print(" age | run | mu | E | grid KS | KS trunc mean(sd) | KS full mean(sd) | full best E (KS)")
for age in ages:
    r = red[np.isclose(red.age, age)]
    b = r.loc[r.ks.idxmin()]
    run, mu, E = int(b.run), float(b.mu), float(b.E)
    def ks(ctx, e):
        _, make = ctx.model(run, age)
        return np.array([ctx.compare(ctx.obs3, ctx.obs3_cdf, make(np.random.RandomState(q), mu, e))["ks_statistic"] for q in seeds])
    kt = ks(ct, E)
    kf = {e: ks(cf, e) for e in (round(E - 0.002, 4), E, round(E + 0.002, 4))}
    eb = min(kf, key=lambda e: kf[e].mean())
    rows.append(dict(age=age, run=run, mu=mu, E=E, grid=b.ks, trunc=kt.mean(), trunc_sd=kt.std(), full=kf[E].mean(),
                     full_sd=kf[E].std(), full_bestE=eb, full_best=kf[eb].mean()))
    print(f" {age:4.1f} | {run} | {mu:.2f} | {E:.3f} | {b.ks:.5f} | {kt.mean():.5f}({kt.std():.5f}) | {kf[E].mean():.5f}({kf[E].std():.5f}) | "
          f"{eb:.3f} ({kf[eb].mean():.5f})  [{time.time() - t0:.0f} s]", flush=True)
pd.DataFrame(rows).to_csv(f"A7_m15_full_valley_{key}.csv", index=False)
