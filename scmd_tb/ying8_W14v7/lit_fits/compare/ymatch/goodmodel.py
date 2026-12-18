#!/usr/bin/env python3
"""A better-fitting M30 model, then the age gap between isochrone sets.
The production sCMD fit (frozen code, Ying's box mu 14.6-14.9 / E 0-0.10, ridge cut, artificial stars, binaries 0.012,
CRN seed) with the present-day mass-function slope as a nuisance parameter instead of Ying's global -0.80 (Ebrahimi+20).
Literature: M30 is core-collapsed; Cadelano+20 measure local slopes +0.45 (10-37"), -0.63 (37-65"), -1.02 (65-100"),
so the slope over our fit stars is ~ -0.3 (WHY.md item 12). Grid: alpha -0.8 / -0.5 / -0.3 / 0.0 / +0.4.
Models (same physics set; W and the real tracks share the M30 cluster V&C colour table, Ying's isochrones carry his own):
  W        W v1.4 Ying-matched (iso_wym; his Z, alexcoef 1.0), M30_WYM setup
  real     DSEP4 Monte Carlo on, fine masses; pyeep above the turnoff, main sequence rebuilt from the tracks (trackfix_fine/
           tracks.<run>), dsep path of the M30_D4F setup
  realnosw the same with 0.60-0.69 Msun rerun without the low-mass physics switch (trackfix_fine/medm.<run>)
  Y        Ying's isochrones (M30_yingiso setup)
For each (alpha, age): best cell over mu 14.56-14.96 (0.04, extended 0.04 past Ying's box so edge solutions are visible) x
E 0-0.06 (0.01), then mu 0.01 x E 0.001 around the 3 best. Ages 11.6-14.0 every 0.4, 15, 16 (on every model's grid).
    goodmodel.py RUN MODEL -> goodmodel/<MODEL>_<RUN>.csv"""
import json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
run, model = int(sys.argv[1]), sys.argv[2]
ALPHAS = (-0.8, -0.5, -0.3, 0.0, 0.4)
AGES = (11.6, 12.0, 12.4, 12.8, 13.2, 13.6, 14.0, 15.0, 16.0)
base, over = {"W": ("M30_WYM", {}),
              "real": ("M30_D4F", {"iso": f"{HERE}/trackfix_fine/tracks.{{run}}", "iso_format": "dsep"}),
              "realnosw": ("M30_D4F", {"iso": f"{HERE}/trackfix_fine/medm.{{run}}", "iso_format": "dsep"}),
              "Y": ("M30_yingiso", {})}[model]
js = dict(json.load(open(f"{F}/{base}/setup.json")), **over)
os.makedirs(f"{HERE}/goodmodel", exist_ok=True)
outp = f"{HERE}/goodmodel/{model}_{run}.csv"
rec = pd.read_csv(outp).to_dict("records") if os.path.exists(outp) else []
done = {(r["alpha"], r["age"]) for r in rec}
for alpha in ALPHAS:
    S = Setup(**{k: v for k, v in dict(js, imf_slope=alpha).items() if k in Setup.__dataclass_fields__})
    ctx = context(S)
    for age in AGES:
        if (alpha, age) in done:
            continue
        t0 = time.time()
        try:
            _, make = ctx.model(run, age)
        except Exception as ex:                                    # noqa: BLE001
            print(model, alpha, age, "no isochrone", repr(ex)[:60], flush=True); continue
        sc = lambda mu, e: ctx.stage3(c)["ks_statistic"] if (c := make(np.random.RandomState(S.crn_seed), float(mu), float(e))) is not None else 9.0
        seen = {(float(mu), float(e)): sc(mu, e) for mu in np.round(np.arange(14.56, 14.961, 0.04), 3) for e in np.round(np.arange(0, 0.0601, 0.01), 4)}
        for (m0, e0), _ in sorted(seen.items(), key=lambda kv: kv[1])[:3]:
            for mu in np.round(np.arange(m0 - 0.02, m0 + 0.0201, 0.01), 3):
                for e in np.round(np.arange(max(0, e0 - 0.005), e0 + 0.00501, 0.001), 4):
                    seen.setdefault((float(mu), float(e)), sc(mu, e))
        (bm, be), bk = min(seen.items(), key=lambda kv: kv[1])
        rec.append(dict(run=run, model=model, alpha=alpha, age=age, ks=bk, mu=bm, E=be))
        pd.DataFrame(rec).to_csv(outp, index=False)
        print(f"{model} {run} alpha {alpha:+.1f} {age:4.1f} Gyr: KS {bk:.5f} at mu {bm}, E {be} ({time.time() - t0:.0f}s)", flush=True)
