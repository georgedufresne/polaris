#!/usr/bin/env python3
"""Is the star-count trade-off (data: more turnoff, fewer faint MS stars than the models) a mass-function effect? The
present-day mass function slope (Ying's Table 5: -0.80 for M30, a core-collapsed cluster) is varied, -0.8 / -0.5 / -0.2,
for W Ying-matched (M30_WYM setup) and the real fine-mass tracks (M30_D4F setup; their isochrones are trustworthy to
14 Gyr only), everything else as production. Best cell per (set, age) as in cut_test.py (copied from it, ONE change).
    imf_test.py RUN -> imf_test_<RUN>.csv"""
import json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
MODELS = {"W": f"{F}/M30_WYM/setup.json", "real": f"{F}/M30_D4F/setup.json"}
AGES = (12.0, 13.0, 14.0, 15.0, 16.0)
run = int(sys.argv[1])
rec = []
for model, sp in MODELS.items():
    js = json.load(open(sp))
    for slope in (-0.8, -0.5, -0.2):
        S = Setup(**{k: v for k, v in dict(js, imf_slope=slope).items() if k in Setup.__dataclass_fields__})
        ctx = context(S)
        for age in AGES:
            t0 = time.time()
            _, make = ctx.model(run, age)

            def score(mu, e):
                cat = make(np.random.RandomState(S.crn_seed), float(mu), float(e))
                return ctx.stage3(cat)["ks_statistic"] if cat is not None else 9.0
            seen = {}
            for mu in np.round(np.arange(14.56, 14.961, 0.04), 3):
                for e in np.round(np.arange(0.0, 0.0601, 0.01), 4):
                    seen[(float(mu), float(e))] = score(mu, e)
            for (mu0, e0), _ in sorted(seen.items(), key=lambda kv: kv[1])[:3]:
                for mu in np.round(np.arange(mu0 - 0.02, mu0 + 0.0201, 0.01), 3):
                    for e in np.round(np.arange(max(0.0, e0 - 0.005), e0 + 0.00501, 0.001), 4):
                        k = (float(mu), float(e))
                        if k not in seen:
                            seen[k] = score(mu, e)
            (bmu, be), bks = min(seen.items(), key=lambda kv: kv[1])
            rec.append(dict(run=run, model=model, imf_slope=slope, age=age, ks=bks, mu=bmu, E=be, n_target=ctx.n_target))
            print(f"{model} slope {slope:+.1f} {age:4.1f}: best KS {bks:.5f} at mu {bmu}, E {be}  (n_target {ctx.n_target}, "
                  f"{len(seen)} cells, {time.time() - t0:.0f}s)", flush=True)
            pd.DataFrame(rec).to_csv(f"{Z}/imf_test_{run}.csv", index=False)
