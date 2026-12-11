import json, sys, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
from posterior_lit import SPEC
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
# kernel range and null shape for all 12
for fit, sp in SPEC.items():
    if not sp.get("prod_dir") or fit == "M55A_W": continue
    b = pd.read_csv(sp["prod_dir"] + "/bootstrap_2d_ks_results.csv").ks_statistic.values
    m0, s0 = b.mean(), b.std(); k = gaussian_kde(b)
    print(f"{fit:16s} null max z {(b.max()-m0)/s0:+.2f}; frac > m0+3s0 {np.mean(b > m0+3*s0):.4f} (Gauss 0.0013); > m0+4s0 {np.mean(b>m0+4*s0):.4f}; KDE(z4)/KDE(z0) {float(k(m0+4*s0)/k(m0)):.4f}")
# independent run bootstrap for NGC4147_W prior + NaN check
core = json.load(open(f"{E8}/lit_boxes/S1_scripts/boxes_core.json"))["NGC4147"]
G = f"{E8}/fits/NGC4147_refined"
d = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
print("NaN KS rows:", int(d.ks_statistic.isna().sum()), " non-finite:", int((~np.isfinite(d.ks_statistic)).sum()))
lim = {int(k): v for k, v in json.load(open(f"{E8}/fits/NGC4147/age_limits.json")).items()}
d = d[d.age_gyr < d.simulation_id.map(lim) - 1e-6]
runs = sorted(set(int(x) for x in open(f"{G}/runs.txt").read().split()) & set(d.simulation_id.unique()))
d = d[d.simulation_id.isin(runs)]
b = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = b.mean(), b.std(); kde = gaussian_kde(b)
x = d[d.ks_statistic <= m0 + 3*s0].copy()
x["s"] = kde(x.ks_statistic.values) * np.exp(-0.5*((x.distance_modulus-2.68*x.extinction_ebv-core["mu0"])/core["mu0_sd"])**2 - 0.5*((x.extinction_ebv-core["E68"])/core["E68_sd"])**2)
w = x.groupby(["simulation_id","age_gyr"]).s.max().reset_index()
W = w.groupby("simulation_id").s.sum().reindex(runs, fill_value=0).values
A = (w.s*w.age_gyr).groupby(w.simulation_id).sum().reindex(runs, fill_value=0).values
rng = np.random.default_rng(1)
n = len(runs); bm = []
for i in range(4000):
    c = np.bincount(rng.integers(0, n, n), minlength=n)
    bm.append((c@A)/(c@W))
print("NGC4147_W prior mean", (A.sum()/W.sum()).round(3), "independent run-bootstrap sd", np.std(bm).round(4), "runs in universe", n, "with weight", int((W>0).sum()))
# bootstrap restricted to weighted runs only (universe = runs with weight)
Wp, Ap = W[W>0], A[W>0]; m = len(Wp); bm2 = []
for i in range(4000):
    c = np.bincount(rng.integers(0, m, m), minlength=m); bm2.append((c@Ap)/(c@Wp))
print("  universe = weighted runs only:", np.std(bm2).round(4))
# split-half check of MC: two random halves of the runs
diffs = []
for i in range(400):
    p = rng.permutation(n); h1, h2 = p[:n//2], p[n//2:]
    diffs.append(A[h1].sum()/W[h1].sum() - A[h2].sum()/W[h2].sum())
print("  split-half: sd(diff)/2 =", (np.std(diffs)/2).round(4), "(expected MC sd of the full mean)")
