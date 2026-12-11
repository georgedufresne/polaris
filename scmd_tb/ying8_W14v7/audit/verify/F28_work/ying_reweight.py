"""F28: Ying's own M55 2D-KS results (Catherine/M55/utile/M55_2dks_chi2.csv, his published rule: Gaussian weight in KS-KSmin,
s=0.003, as in A8_work/ying_posterior_diagnostics.py) split by [alpha/Fe], and importance-reweighted from the sampled
alpha prior (N(0.2,0.1) on the 0.2 grid) to Table 4's N(0.4,0.1). Also run-level bootstrap of our W shift."""
import numpy as np, pandas as pd
from scipy.stats import norm
def pgrid(a, m, s=0.1):
    return norm.cdf((a + 0.1 - m) / s) - norm.cdf((a - 0.1 - m) / s)
zv = pd.read_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_work/zvar_M55.csv").set_index("mc_num")
a_all = zv.alphafe.round(2)
print(f"Zenodo M55 all {len(zv)} sets: alphafe mean {zv.alphafe.mean():.3f} sd {zv.alphafe.std():.3f}; counts {a_all.value_counts().sort_index().to_dict()}; FeH {zv.FeH.mean():.3f}+-{zv.FeH.std():.3f}")
d = pd.read_csv("/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M55/utile/M55_2dks_chi2.csv")
print("columns", list(d.columns))
d = d[d.chi2 < 1].copy(); d["age"] = d.age / 1000
d["alphafe"] = d.mc_num.map(zv.alphafe).round(2); d["FeH"] = d.mc_num.map(zv.FeH)
w = np.exp(-0.5 * ((d.chi2 - d.chi2.min()) / 0.003) ** 2).values; w /= w.sum()
m = np.sum(w * d.age); s = np.sqrt(np.sum(w * (d.age - m) ** 2))
print(f"Ying M55 rule s=0.003: age {m:.2f}+-{s:.2f}; <afe> {np.sum(w*d.alphafe):.3f}; <FeH> {np.sum(w*d.FeH):.3f}")
for g, dd in d.groupby("alphafe"):
    ww = w[d.index.get_indexer(dd.index)]
    if ww.sum() < 1e-6: continue
    mg = np.sum(ww * dd.age) / ww.sum()
    print(f"   afe {g:+.1f}: runs {dd.mc_num.nunique():5d} weight {ww.sum():.3f} age {mg:.2f} best KS {dd.chi2.min():.4f} "
          f"mu {np.sum(ww*dd.dm)/ww.sum():.3f} E {np.sum(ww*dd.red)/ww.sum():.3f} FeH {np.sum(ww*dd.FeH)/ww.sum():.3f}")
r = pgrid(d.alphafe.values, 0.4) / pgrid(d.alphafe.values, 0.2)
w2 = w * r; w2 /= w2.sum()
m2 = np.sum(w2 * d.age); s2 = np.sqrt(np.sum(w2 * (d.age - m2) ** 2))
rw = pd.Series(w2).groupby(d.mc_num.values).sum()
print(f"   reweighted to N(0.4,0.1): age {m2:.2f}+-{s2:.2f} (shift {m2-m:+.2f}); <afe> {np.sum(w2*d.alphafe):.3f}; <FeH> {np.sum(w2*d.FeH):.3f}; ESS runs {1/np.sum(rw**2):.0f}")
# bootstrap our W shift over runs
p = pd.read_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/M55_refined/posterior_strict/posterior_weights.csv",
                usecols=["simulation_id", "age_gyr", "P_KS_normalized", "alphafe"])
p["a"] = p.alphafe.round(2); p["r"] = pgrid(p.a.values, 0.4) / pgrid(p.a.values, 0.2)
g = p.assign(w=p.P_KS_normalized, wa=p.P_KS_normalized * p.age_gyr, w2=p.P_KS_normalized * p.r,
             w2a=p.P_KS_normalized * p.r * p.age_gyr).groupby("simulation_id")[["w", "wa", "w2", "w2a"]].sum()
# include all 1000 runs (runs with zero weight count in resampling)
runs = [int(x) for x in open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits/M55_refined/runs.txt").read().split()]
g = g.reindex(runs, fill_value=0.0).values
rng = np.random.default_rng(1); sh = []
for _ in range(2000):
    x = g[rng.integers(0, len(g), len(g))].sum(0)
    sh.append(x[3] / x[2] - x[1] / x[0])
sh = np.array(sh)
print(f"Our W M55 strict, run bootstrap (n_runs={len(g)}): shift {np.mean(sh):+.2f} +- {np.std(sh):.2f} Gyr (16-84%: {np.percentile(sh,16):+.2f} {np.percentile(sh,84):+.2f})")
