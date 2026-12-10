import json, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from isochronetoolbox.scmd import Setup, context
d="/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/NGC4147_refined"
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
t=time.time(); ctx = context(S); print("ctx", time.time()-t)
print(S.crn, S.crn_seed, len(S.dm), S.dm[:3], S.ebv[:3])
t=time.time(); _, make = ctx.model(10742, 12.1); print("model", time.time()-t)
for s in [S.crn_seed, 5]:
    t=time.time(); cat = make(np.random.RandomState(s), 16.41, 0.002); k=ctx.stage3(cat)["ks_statistic"]; print(s, k, time.time()-t)
