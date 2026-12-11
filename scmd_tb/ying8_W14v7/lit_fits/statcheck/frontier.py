"""Is the product-max cell of a passing (run, age) on the frontier of the scored set, i.e. does it have an UNSCORED
in-grid lattice neighbour (mu +-0.01, E +-0.001) with a higher prior? If so the KS-only minimiser may truncate the
max of f(KS) x prior. Vectorised."""
import json, sys, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
CL = sys.argv[1]
core = json.load(open(f"{E8}/lit_boxes/S1_scripts/boxes_core.json"))[CL]
G = f"{E8}/fits/{CL}_refined"
lim = {int(k): v for k, v in json.load(open(f"{E8}/fits/{CL}/age_limits.json")).items()}
d = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
d = d[(d.age_gyr < d.simulation_id.map(lim) - 1e-6) & d.simulation_id.isin(set(int(x) for x in open(f"{G}/runs.txt").read().split()))].copy()
b = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = b.mean(), b.std(); kde = gaussian_kde(b)
pri = lambda mu, e: np.exp(-0.5*((mu-2.68*e-core["mu0"])/core["mu0_sd"])**2 - 0.5*((e-core["E68"])/core["E68_sd"])**2) * (e >= 0)
d["it"] = np.round(d.age_gyr*10).astype(np.int64)
d["im"] = np.round(d.distance_modulus*100).astype(np.int64); d["ie"] = np.round(d.extinction_ebv*1000).astype(np.int64)
key = lambda r, t, m, e: ((r*1000 + t)*10000 + m)*1000 + e
scored = set(key(d.simulation_id.values, d.it.values, d.im.values, d.ie.values).tolist())
x = d[d.ks_statistic <= m0 + 3*s0].copy()
x["s"] = kde(x.ks_statistic.values) * pri(x.distance_modulus.values, x.extinction_ebv.values)
x = x[x.s > 0]
bm = x.loc[x.groupby(["simulation_id","age_gyr"]).s.idxmax()]
setup = json.load(open(f"{G}/setup.json"))
emin, emax = int(round(setup["ebv_grid"][0]*1000)), int(round(np.arange(*setup["ebv_grid"])[-1]*1000))
mmin, mmax = int(round(setup["dm_grid"][0]*100)), int(round(np.arange(*setup["dm_grid"])[-1]*100))
p0 = pri(bm.distance_modulus.values, bm.extinction_ebv.values)
gain = np.ones(len(bm))
for a in (-1, 0, 1):
    for c in (-1, 0, 1):
        if a == 0 and c == 0: continue
        mm, ee = bm.im.values + a, bm.ie.values + c
        ok = (ee >= emin) & (ee <= emax) & (mm >= mmin) & (mm <= mmax)
        k = key(bm.simulation_id.values, bm.it.values, mm, ee)
        uns = np.array([kk not in scored for kk in k.tolist()]) & ok
        g = pri(mm/100, ee/1000) / p0
        gain = np.where(uns & (g > gain), g, gain)
fr = gain > 1.0 + 1e-12
w = bm.s.values
print(f"{CL}: passing (run,age) {len(bm)}; product-max cell with an unscored in-grid neighbour of higher prior: "
      f"{fr.sum()} ({fr.mean():.3f}; weight share {w[fr].sum()/w.sum():.3f}); prior gain of that neighbour pct 50/90/max "
      f"{np.percentile(gain[fr],50):.3f}/{np.percentile(gain[fr],90):.3f}/{gain[fr].max():.3f}; "
      f"mean age of frontier pairs {np.sum(w[fr]*bm.age_gyr.values[fr])/w[fr].sum():.2f} vs others {np.sum(w[~fr]*bm.age_gyr.values[~fr])/w[~fr].sum():.2f}")
