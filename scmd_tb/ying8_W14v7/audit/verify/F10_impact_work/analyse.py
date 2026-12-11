import pandas as pd, numpy as np, glob
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("exp_[1-4].csv"))])
cols = [c for c in d.columns if c.startswith("real_") or c.endswith("_fb0")]
g = d.groupby(["age", "mu", "E"])[cols].mean().reset_index()   # mean over the 2 model seeds
CUT = 0.0468
out = []
def summ(name, ks):
    t = g.assign(k=ks)
    prof = t.groupby("age").k.min()
    best = t.loc[t.k.idxmin()]
    p = t[t.k <= CUT]
    w = np.exp(-0.5 * ((t.k - t.k.min()) / 0.0067) ** 2)   # smooth weight, sd = bootstrap-null sd
    out.append(dict(case=name, best_age=best.age, best_mu=best.mu, best_E=best.E, best_ks=round(best.k, 4),
                    n_pass=len(p), pass_age=round(p.age.mean(), 3) if len(p) else np.nan,
                    pass_age_sd=round(p.age.std(), 3) if len(p) else np.nan,
                    wmean_age=round(np.average(t.age, weights=w), 3), wmean_mu=round(np.average(t.mu, weights=w), 3),
                    wmean_E=round(np.average(t.E, weights=w), 3)))
    return prof
profs = {}
for c in cols:
    if c.endswith("_fb0") and c.startswith("T"):
        continue
    profs[c] = summ(c, g[c])
for tn in ["T0", "T25c", "T54c", "T25u"]:
    k = (g[f"{tn}_s101_fb0"] + g[f"{tn}_s202_fb0"]) / 2
    profs[tn] = summ(f"mock {tn} (2 truth seeds avg) fitted fb=0", k)
    for s in ("s101", "s202"):
        summ(f"mock {tn}_{s} fitted fb=0", g[f"{tn}_{s}_fb0"])
pd.set_option("display.width", 250)
r = pd.DataFrame(out); print(r.to_string(index=False))
print("\nprofile min KS per age (mean of 2 model seeds):")
print(pd.DataFrame(profs).round(4).to_string())
r.to_csv("summary.csv", index=False); pd.DataFrame(profs).to_csv("profiles.csv")
