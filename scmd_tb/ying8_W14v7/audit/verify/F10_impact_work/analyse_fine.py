import pandas as pd, numpy as np, glob
g = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("fine_[1-6].csv"))]).reset_index(drop=True)
CUT = 0.0468
cols = [c for c in g.columns if c not in ("age", "mu", "E")]
out, profs = [], {}
for c in cols:
    t = g.assign(k=g[c]); prof = t.groupby("age").k.min(); profs[c] = prof
    best = t.loc[t.k.idxmin()]; p = t[t.k <= CUT]
    w = np.exp(-0.5 * ((t.k - t.k.min()) / 0.0067) ** 2)
    # 3-age-bin smoothed profile minimum (reduces single-cell noise)
    sm = prof.rolling(3, center=True, min_periods=2).mean()
    out.append(dict(case=c, best_age=best.age, best_mu=best.mu, best_E=best.E, best_ks=round(best.k, 4),
                    smooth_prof_min_age=sm.idxmin(), n_pass=len(p),
                    pass_age=round(p.age.mean(), 3) if len(p) else np.nan, pass_sd=round(p.age.std(), 3) if len(p) else np.nan,
                    pass_mu=round(p.mu.mean(), 3) if len(p) else np.nan, pass_E=round(p.E.mean(), 3) if len(p) else np.nan,
                    wmean_age=round(np.average(t.age, weights=w), 3), wsd_age=round(np.sqrt(np.average((t.age-np.average(t.age, weights=w))**2, weights=w)), 3)))
pd.set_option("display.width", 250)
r = pd.DataFrame(out); print(r.to_string(index=False))
print("\nprofile min KS per age:"); print(pd.DataFrame(profs).round(4).to_string())
r.to_csv("fine_summary.csv", index=False); pd.DataFrame(profs).to_csv("fine_profiles.csv")
