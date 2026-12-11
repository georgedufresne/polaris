"""Effect of the main-sequence width deficit on the 2D-KS age valley: at the production grid's best cell of each age
(A5's per-(run, age) reduction, inside the prior box), the KS of sCMDs drawn with the production settings and with an
extra independent Gaussian scatter per band (sigma = colour excess / sqrt 2, the 47 Tuc preset's form), averaged over
seeds.  The cell (run, mu, E) is kept fixed; one optional pass re-optimises E in +-0.004 steps.
    A7_width_valley.py CLUSTER KEY SIGMA_COLOUR [NSEED] [AGES]"""
import json
import sys
import time
import numpy as np
import pandas as pd
from A7_common import setup
from isochronetoolbox.scmd import context

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITDIR = {"M15_D4": f"{B}/m15_final_mc_refined", "M15_yi": f"{B}/m15_final_yingiso_refined", "Tuc_D4": f"{B}/tuc_final_mc_refined",
          "NGC4147_W": f"{B}/ying8_W14v7/fits/NGC4147_refined", "NGC4147_yi": f"{B}/ying8_W14v7/fits/NGC4147_yingiso_refined",
          "NGC5053_W": f"{B}/ying8_W14v7/fits/NGC5053_refined", "NGC5466_W": f"{B}/ying8_W14v7/fits/NGC5466_refined",
          "NGC6362_W": f"{B}/ying8_W14v7/fits/NGC6362_refined", "M55_W": f"{B}/ying8_W14v7/fits/M55_refined", "M30_W": f"{B}/ying8_W14v7/fits/M30_refined"}
RED = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work/red"
cl, key, sc = sys.argv[1], sys.argv[2], float(sys.argv[3])
nseed = int(sys.argv[4]) if len(sys.argv) > 4 else 6
ages = [float(a) for a in sys.argv[5].split(",")] if len(sys.argv) > 5 else None
t0 = time.time()
fd = FITDIR[key]
over = {k: v for k, v in json.load(open(f"{fd}/setup.json")).items()}
s = setup(cl, **{k: over[k] for k in over})
ctx = context(s)
red = pd.read_csv(f"{RED}/{key}_noagelim.csv")
if ages is None:
    ages = sorted(set(np.round(np.arange(np.ceil(red.age.min()), red.age.max() + 0.01, 1.0), 1)))
sig = sc / np.sqrt(2.0)
print(f"{cl} {key}: fit stars {ctx.n_target}; extra sigma per band {sig:.4f} (colour {sc:.4f}); seeds {nseed}; context {time.time() - t0:.0f} s")
print(" age | run | mu | E | grid KS | KS prod: seed CRN, mean(sd) over seeds | KS +scatter: mean(sd) | diff | best E +scatter (KS)")
rows = []
for age in ages:
    r = red[np.isclose(red.age, age)]
    if not len(r):
        continue
    b = r.loc[r.ks.idxmin()]
    run, mu, E = int(b.run), float(b.mu), float(b.E)
    _, make = ctx.model(run, age)
    def ks_of(seed, sv, e=E):
        ctx.s.extra_sigma_v = ctx.s.extra_sigma_i = sv
        cat = make(np.random.RandomState(seed), mu, e)
        return ctx.compare(ctx.obs3, ctx.obs3_cdf, cat)["ks_statistic"]
    seeds = [s.crn_seed] + [1000 + k for k in range(nseed - 1)]
    k0 = np.array([ks_of(q, 0.0) for q in seeds])
    k1 = np.array([ks_of(q, sig) for q in seeds])
    # re-optimise E with the extra scatter (mean over the same seeds)
    best_e = (E, k1.mean())
    for de in (-0.008, -0.004, 0.004, 0.008):
        e2 = round(E + de, 4)
        if e2 < s.ebv_grid[0] - 1e-9 or e2 > s.ebv_grid[1]:
            continue
        kk = np.mean([ks_of(q, sig, e2) for q in seeds[:3]])
        if kk < best_e[1]:
            best_e = (e2, kk)
    ctx.s.extra_sigma_v = ctx.s.extra_sigma_i = 0.0
    rows.append(dict(age=age, run=run, mu=mu, E=E, grid_ks=b.ks, crn=k0[0], prod=k0.mean(), prod_sd=k0.std(),
                     scat=k1.mean(), scat_sd=k1.std(), bestE=best_e[0], bestE_ks=best_e[1]))
    print(f" {age:4.1f} | {run} | {mu:.2f} | {E:.3f} | {b.ks:.5f} | {k0[0]:.5f}, {k0.mean():.5f}({k0.std():.5f}) | "
          f"{k1.mean():.5f}({k1.std():.5f}) | {k1.mean() - k0.mean():+.5f} | {best_e[0]:.3f} ({best_e[1]:.5f})", flush=True)
out = pd.DataFrame(rows)
out.to_csv(f"F20_width_valley_{key}.csv", index=False)
i0, i1 = out["prod"].idxmin(), out["scat"].idxmin()
print(f"seed-averaged valley minimum: production {out.age[i0]} Gyr ({out['prod'][i0]:.5f}); with scatter {out.age[i1]} Gyr ({out['scat'][i1]:.5f})")
# weighted mean age over the per-age best cells with a Gaussian-in-KS weight of the null width (illustration only)
print(f"done in {time.time() - t0:.0f} s")
