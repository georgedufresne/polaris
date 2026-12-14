import sys, json, time
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context
t0 = time.time()
base = json.load(open(sys.argv[1]))
s = Setup(**{k: v for k, v in base.items() if k in Setup.__dataclass_fields__})
ctx = context(s); t1 = time.time(); print("context", t1 - t0, "n_target", ctx.n_target, "obs3", len(ctx.obs3), flush=True)
run, age, dm, e = int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
age_yr, make = ctx.model(run, age); t2 = time.time(); print("model", t2 - t1, flush=True)
for k in range(3):
    t = time.time(); cat = make(np.random.RandomState(s.crn_seed), dm, e); r = ctx.stage3(cat); print(k, r["ks_statistic"], time.time() - t, flush=True)
