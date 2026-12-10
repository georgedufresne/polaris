"""F07 verification: is the grid's per-(run,age) best KS biased low vs other seeds, and why?
A: best cell, fixed (mu,E): CRN seed vs 30 other seeds.
B: same (run,age), off-optimum point (mu+3 steps, E+3 steps): CRN vs 30 seeds (no CRN selection there -> tests 'lucky seed').
C: 4 other seeds, each with its own 8-neighbour descent on the (mu,E) grid from the best cell: min_s vs CRN min.
D: 6 random near-cut (run,age) cells (z in [1,3]) at stored (mu,E): CRN vs 6 seeds.
   seedtest.py KEY FITDIR -> seedtest_KEY.csv"""
import json, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from isochronetoolbox.scmd import Setup, context
key, d = sys.argv[1], sys.argv[2]
S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
ctx = context(S)
boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv", usecols=["ks_statistic"]).ks_statistic.values
m0, s0 = boot.mean(), boot.std()
red = pd.read_csv(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work/red/{key}.csv")
b = red.loc[red.ks.idxmin()]
dm, eb = np.round(np.asarray(S.dm), 4), np.round(np.asarray(S.ebv), 4)
rows = []
t0 = time.time()
def ks(make, seed, mu, E):
    return ctx.stage3(make(np.random.RandomState(seed), mu, E))["ks_statistic"]
_, make = ctx.model(int(b.run), float(b.age))
SEEDS = [7000 + i for i in range(30)]
# A
for s in [S.crn_seed] + SEEDS:
    rows.append(dict(test="A", run=b.run, age=b.age, mu=b.mu, E=b.E, seed=s, ks=ks(make, s, b.mu, b.E), ks_grid=b.ks))
# B
i0, j0 = int(np.argmin(abs(dm - b.mu))), int(np.argmin(abs(eb - b.E)))
iB = i0 - 3 if i0 + 3 >= len(dm) else i0 + 3; jB = j0 - 3 if j0 + 3 >= len(eb) else j0 + 3
for s in [S.crn_seed] + SEEDS:
    rows.append(dict(test="B", run=b.run, age=b.age, mu=dm[iB], E=eb[jB], seed=s, ks=ks(make, s, dm[iB], eb[jB]), ks_grid=np.nan))
print(key, "A,B done", time.time() - t0, flush=True)
# C
for s in SEEDS[:4]:
    cache = {}
    def f(i, j):
        if (i, j) not in cache: cache[(i, j)] = ks(make, s, dm[i], eb[j])
        return cache[(i, j)]
    i, j = i0, j0; cur = f(i, j); start = cur
    while True:
        nb = [(i + a, j + c) for a in (-1, 0, 1) for c in (-1, 0, 1) if (a, c) != (0, 0) and 0 <= i + a < len(dm) and 0 <= j + c < len(eb)]
        v = [(f(*p), p) for p in nb]; best = min(v)
        if best[0] < cur: cur, (i, j) = best[0], best[1]
        else: break
        if time.time() - t0 > 200: break
    rows.append(dict(test="C", run=b.run, age=b.age, mu=dm[i], E=eb[j], seed=s, ks=cur, ks_grid=b.ks, ks_start=start, n_eval=len(cache)))
    print(key, "C seed", s, start, cur, len(cache), time.time() - t0, flush=True)
# D
z = (red.ks - m0) / s0
cand = red[(z > 1) & (z < 3)].sample(n=min(6, int(((z > 1) & (z < 3)).sum())), random_state=1)
for r in cand.itertuples():
    _, mk = ctx.model(int(r.run), float(r.age))
    for s in [S.crn_seed] + SEEDS[:6]:
        rows.append(dict(test="D", run=r.run, age=r.age, mu=r.mu, E=r.E, seed=s, ks=ks(mk, s, r.mu, r.E), ks_grid=r.ks))
    if time.time() - t0 > 280: break
df = pd.DataFrame(rows); df["null_mean"], df["null_sd"] = m0, s0; df["key"] = key
df.to_csv(f"seedtest_{key}.csv", index=False)
print(key, "done", time.time() - t0)
