"""STATCHECK: independent re-implementation of the 'prior' estimator (no import of posterior_lit) + stress variants."""
import json, sys, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
CL = sys.argv[1]; FIT = sys.argv[2]
G = f"{E8}/fits/{CL}_refined"
core = json.load(open(f"{E8}/lit_boxes/S1_scripts/boxes_core.json"))[sys.argv[3]]
lim = {int(k): v for k, v in json.load(open(f"{E8}/fits/{CL}/age_limits.json")).items()}
d = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
out = {}
dup = d.duplicated(["simulation_id","age_gyr","distance_modulus","extinction_ebv"], keep=False)
out["dup_rows"] = int(dup.sum())
if dup.any():
    g = d[dup].groupby(["simulation_id","age_gyr","distance_modulus","extinction_ebv"]).ks_statistic
    out["dup_ks_spread_max"] = float((g.max()-g.min()).max())
d = d[d.age_gyr < d.simulation_id.map(lim) - 1e-6]
runs = set(int(x) for x in open(f"{G}/runs.txt").read().split())
d = d[d.simulation_id.isin(runs)]
boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values
m0, s0 = boot.mean(), boot.std()
kde = gaussian_kde(boot)
R = 2.68
def prior(mu, e, c=core["mu0"]):
    return np.exp(-0.5*((mu-R*e-c)/core["mu0_sd"])**2 - 0.5*((e-core["E68"])/core["E68_sd"])**2) * (e >= 0)
def summ(w, a):
    w = w/w.sum(); m = np.sum(w*a); return round(float(m),3), round(float(np.sqrt(np.sum(w*(a-m)**2))),3)
def rule(k=3.0, agg="max", norm_rt=False, kern="kde"):
    x = d[d.ks_statistic <= m0 + k*s0].copy()
    f = kde(x.ks_statistic.values) if kern == "kde" else np.ones(len(x))
    pi = prior(x.distance_modulus.values, x.extinction_ebv.values)
    x["s"] = f*pi; x["pi"] = pi
    g = x.groupby(["simulation_id","age_gyr"])
    if agg == "max":
        w = g.s.max()
    elif agg == "sum":
        w = g.s.sum()
    if norm_rt:   # prior normalised over the scored cells of each (run, age)
        w = w / g.pi.sum()
    w = w[w > 0]
    a = w.index.get_level_values(1).values
    return summ(w.values, a), int(len(w))
out["null"] = [float(m0), float(s0)]
out["prior_max_k3 (primary, independent)"] = rule()
out["prior_max_k2"] = rule(2.0); out["prior_max_k4"] = rule(4.0)
out["prior_sum_over_scored_cells_k3"] = rule(agg="sum")
out["prior_max_normalised_per_(run,age)_k3"] = rule(norm_rt=True)
out["prior_sum_normalised_per_(run,age)_k3"] = rule(agg="sum", norm_rt=True)
# no prior at all on the same rows (strict-like, best by KS among passing, whole grid)
x = d[d.ks_statistic <= m0 + 3*s0]; b = x.loc[x.groupby(["simulation_id","age_gyr"]).ks_statistic.idxmin()]
out["no_prior_whole_grid_k3"] = summ(kde(b.ks_statistic.values), b.age_gyr.values)
# how the product choice differs from the KS choice
x = d[d.ks_statistic <= m0 + 3*s0].copy()
x["s"] = kde(x.ks_statistic.values)*prior(x.distance_modulus.values, x.extinction_ebv.values)
bp = x.loc[x.groupby(["simulation_id","age_gyr"]).s.idxmax()]
bk = x.loc[x.groupby(["simulation_id","age_gyr"]).ks_statistic.idxmin()].set_index(["simulation_id","age_gyr"])
bp = bp.set_index(["simulation_id","age_gyr"])
diff = (bp.distance_modulus != bk.distance_modulus.reindex(bp.index)) | (bp.extinction_ebv != bk.extinction_ebv.reindex(bp.index))
out["(run,age) where product cell != KS cell"] = [int(diff.sum()), int(len(bp))]
# distance in prior sigma of the chosen cells, and of the nearest scored cell, per (run,age)
z = lambda mu, e: np.hypot((mu-R*e-core["mu0"])/core["mu0_sd"], (e-core["E68"])/core["E68_sd"])
zall = d.assign(z=z(d.distance_modulus.values, d.extinction_ebv.values)).groupby(["simulation_id","age_gyr"]).z.min()
zk = z(bk.distance_modulus.values, bk.extinction_ebv.values)
out["KS-best cell prior-distance (sigma) pct 50/84/97.5 over passing (run,age)"] = [round(float(q),2) for q in np.percentile(zk,[50,84,97.5])]
out["nearest SCORED cell to prior centre (sigma), all (run,age): pct 50/84/97.5"] = [round(float(q),2) for q in np.percentile(zall.values,[50,84,97.5])]
out["fraction of all (run,age) with no scored cell within 1 sigma of the prior centre"] = round(float((zall > 1).mean()),3)
# cells per (run, age)
out["scored cells per (run,age) pct 5/50/95"] = [int(q) for q in np.percentile(d.groupby(["simulation_id","age_gyr"]).size(),[5,50,95])]
print(FIT, json.dumps(out, indent=0))
json.dump(out, open(f"{E8}/lit_fits/statcheck/indep_{FIT}.json","w"), indent=1)
