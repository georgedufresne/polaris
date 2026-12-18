#!/usr/bin/env python3
"""Was the Z feed the problem? W isochrones regenerated at Ying's Z (iso_w_z1, --z-factor 1.0) scored exactly as in
cut_test.py (M30_WVC_refined setup = W in Ying's colours, ridge cut; best cell over mu 14.56-14.96 x E 0-0.06 then
refined to 0.01 / 0.001; 12, 14, 16 Gyr) for the 4 cut-test sets; compared with cut_test's W (our Z) and Y rows.
    wz1_score.py -> wz1_score.csv, wz1_score.txt"""
import json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
js = json.load(open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits/M30_WVC_refined/setup.json"))
S = Setup(**{k: v for k, v in dict(js, iso=f"{Z}/iso_w_z1/{{run}}/isos/isochrones_example.txt").items() if k in Setup.__dataclass_fields__})
ctx = context(S)
rec = []
for run in (20814, 20934, 21125, 20201):
    if not os.path.exists(S.iso.format(run=run)):
        continue
    for age in (12.0, 14.0, 16.0):
        _, make = ctx.model(run, age)
        sc = lambda mu, e: ctx.stage3(c)["ks_statistic"] if (c := make(np.random.RandomState(S.crn_seed), float(mu), float(e))) is not None else 9.0
        seen = {(float(mu), float(e)): sc(mu, e) for mu in np.round(np.arange(14.56, 14.961, 0.04), 3) for e in np.round(np.arange(0, 0.0601, 0.01), 4)}
        for (m0, e0), _ in sorted(seen.items(), key=lambda kv: kv[1])[:3]:
            for mu in np.round(np.arange(m0 - 0.02, m0 + 0.0201, 0.01), 3):
                for e in np.round(np.arange(max(0, e0 - 0.005), e0 + 0.00501, 0.001), 4):
                    seen.setdefault((float(mu), float(e)), sc(mu, e))
        (bm, be), bk = min(seen.items(), key=lambda kv: kv[1])
        rec.append(dict(run=run, model="W_YingZ", cut="ridge", age=age, ks=bk, mu=bm, E=be)); print(rec[-1], flush=True)
d = pd.DataFrame(rec); d.to_csv(f"{Z}/wz1_score.csv", index=False)
ct = pd.concat([pd.read_csv(f) for f in sorted(__import__("glob").glob(f"{Z}/cut_test_*.csv"))])
ct = ct[ct.cut == "ridge"][["run", "model", "age", "ks", "mu", "E"]]
allr = pd.concat([ct, d[["run", "model", "age", "ks", "mu", "E"]]])
tab = allr.pivot_table(index=["run", "age"], columns="model", values="ks")
txt = "best KS per set and age (ridge cut, Ying's colours): W at our Z, W at Ying's Z, Ying's isochrones\n" + tab.round(5).to_string()
open(f"{Z}/wz1_score.txt", "w").write(txt + "\n"); print(txt)
