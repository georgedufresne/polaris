import json, sys, numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
from posterior_lit import SPEC
for fit in sys.argv[1:]:
    sp = SPEC[fit]; G = sp["prod_dir"]
    lim = {int(k): v for k, v in json.load(open(sp["prod_lim"])).items()}
    ages = np.array(json.load(open(f"{G}/setup.json"))["ages"])
    d = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr"])
    rl = set(int(x) for x in open(f"{G}/runs.txt").read().split())
    have = d.drop_duplicates().groupby("simulation_id").age_gyr.apply(lambda s: set(np.round(s, 1)))
    gaps = {}
    for r in sorted(rl):
        exp = set(np.round(ages[ages < lim.get(r, -1) - 1e-6], 1))
        miss = exp - have.get(r, set())
        if miss: gaps[r] = sorted(miss)
    nores = [r for r in rl if r not in have.index]
    print(f"{fit}: runs.txt {len(rl)}; runs with missing ages below their limit: {len(gaps)} "
          f"(missing (run,age) {sum(len(v) for v in gaps.values())}); runs with no rows {len(nores)}; example {list(gaps.items())[:3]}")
    allm = np.concatenate([v for v in gaps.values()]) if gaps else np.array([])
    print("   missing ages histogram:", dict(zip(*np.unique(np.floor(allm), return_counts=True))))
