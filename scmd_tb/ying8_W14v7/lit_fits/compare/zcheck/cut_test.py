#!/usr/bin/env python3
"""Could the sCMD selection (the cut) be what pushes W old? Production uses cut="ridge": our ridge-traced fit stars from
the raw photometry (with the colour zero-point map), and each sCMD cut around a ridge traced through it with the observed
settings (warp from the turnoff). Martin's MakeTestCMD cut instead keeps sCMD stars within 0.08 mag (both bands) of the
model's own isochrone, and his data are his fit-star file (0.08 mag around his fiducial): cut="isochrone" here.
For one physics set: W in Ying's colours (the M30_WVC_refined setup, exactly) and Ying's isochrones (M30_yingiso_refined),
each under both cuts, best cell over mu 14.56-14.96 (0.04) x E 0-0.06 (0.01), then mu 0.01 x E 0.001 around the 3 best
(+-0.02, +-0.005), at 12, 14 and 16 Gyr. Only the cut changes between rows of the same model.
    cut_test.py RUN  -> cut_test_<RUN>.csv"""
import json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
MODELS = {"W": f"{F}/M30_WVC_refined/setup.json", "Y": f"{F}/M30_yingiso_refined/setup.json"}
AGES = (12.0, 14.0, 16.0)
run = int(sys.argv[1])
rec = []
for model, sp in MODELS.items():
    js = json.load(open(sp))
    for cut in ("ridge", "isochrone"):
        S = Setup(**{k: v for k, v in dict(js, cut=cut).items() if k in Setup.__dataclass_fields__})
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
            rec.append(dict(run=run, model=model, cut=cut, age=age, ks=bks, mu=bmu, E=be, n_target=ctx.n_target))
            print(f"{model} {cut:9s} {age:4.1f}: best KS {bks:.5f} at mu {bmu}, E {be}  (n_target {ctx.n_target}, "
                  f"{len(seen)} cells, {time.time() - t0:.0f}s)", flush=True)
            pd.DataFrame(rec).to_csv(f"{Z}/cut_test_{run}.csv", index=False)
