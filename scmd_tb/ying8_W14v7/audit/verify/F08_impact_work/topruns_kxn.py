"""F08 impact: is the age preference seen with the K x N one-sample score (A5 a5_diff_noise.py, one run per age)
robust across MC runs?  For each age, take the M runs with the lowest grid KS (refined table, stored mu/E) and re-score
them one-sample against a K x N sCMD (CRN seed) on the actual fit stars.   topruns_kxn.py KEY M AGE1 AGE2 ..."""
import json, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd, importlib.util
from scipy.interpolate import LinearNDInterpolator
from isochronetoolbox.scmd import Setup, context
from isochronetoolbox.scmd.pipeline import _window
from isochronetoolbox.scmd.stats import rank2d
A5 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work"
spec = importlib.util.spec_from_file_location("a5s", f"{A5}/a5_stats.py"); a5s = importlib.util.module_from_spec(spec); spec.loader.exec_module(a5s)
key, M = sys.argv[1], int(sys.argv[2]); ages = [float(a) for a in sys.argv[3:]]
K = 20; t0 = time.time()
d = a5s.FITS[key][2]
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S); N = ctx.n_target; obs = ctx.obs3; oc = rank2d(obs) / len(obs)
red = pd.read_csv(f"{A5}/red/{key}.csv"); nsd = a5s.boot_ks(key).std()
out = []
for a in ages:
    g = red[np.isclose(red.age, a)].nsmallest(M, "ks")
    for c in g.itertuples():
        _, make = ctx.model(int(c.run), a); ctx.n_target = K * N
        try: cat = make(np.random.RandomState(S.crn_seed), float(c.mu), float(c.E))
        finally: ctx.n_target = N
        p = ctx.points(cat); p = p[_window(p, S.ks_window)]
        f = LinearNDInterpolator(p, rank2d(p) / len(p), fill_value=0)
        ks = np.percentile(np.abs(oc - f(obs)), 95)
        out.append(dict(key=key, age=a, run=int(c.run), mu=c.mu, E=c.E, ks_grid=c.ks, ks_kxn=ks))
        print(out[-1], f"{time.time()-t0:.0f}s", flush=True)
o = pd.DataFrame(out); o.to_csv(f"topruns_{key}_{sys.argv[3]}.csv", index=False)
s = o.groupby("age").agg(grid_min=("ks_grid", "min"), kxn_min=("ks_kxn", "min"), kxn_median=("ks_kxn", "median"), n=("run", "size"))
s["kxn_min_minus_best"] = s.kxn_min - s.kxn_min.min(); s["in_null_sd"] = s.kxn_min_minus_best / nsd
print(f"null sd {nsd:.4f}"); print(s.round(4)); print(f"total {time.time()-t0:.0f}s")
