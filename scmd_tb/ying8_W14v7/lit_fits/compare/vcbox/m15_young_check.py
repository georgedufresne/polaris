"""Why is M15_VCBOX99 young (12.10 +- 0.50 vs Ying 2025 Table 7 13.39 +- 0.39)? Read-only checks on the finished fit.

2026-12-27. From fits/M15_VCBOX99_refined (W8 isochrones, his recipe and box, KS 99th, 1000 sets):
1. KS profile: best KS per age over all sets and (mu, E) in the box, and sets passing the strict cut per age.
2. The same strict posterior (lowest-KS cell per set and age, cut at null mean + 3 sd, weight = bootstrap-null KDE
   density) with (mu606, E) held near fixed points:
   - Martin's Table 7 2D-KS row (mu606 15.49, E 0.08);
   - the literature distance and reddening (lit_boxes/BOXES.md: mu0 15.119 +- 0.072, E68 0.1007 +- 0.0123,
     mu606 = mu0 + 2.68 E68 -> 15.389), the box being his (15.3-15.6, E 0.08-0.15);
   - our own best cell, for reference.
   A cell is "near" when |mu - mu*| <= 0.005 and |E - E*| <= 0.0055 (grid 0.01 in mu, refined E 0.001).
3. Implied true modulus mu0 = mu606 - 2.68 E (A606 = 2.68 E68, the lit_boxes conversion behind mu606 15.389).
Output: m15_young_check.txt here.
"""
import os
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde

HERE = os.path.dirname(os.path.abspath(__file__))
V = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits", "M15_VCBOX99_refined")
out = []
say = lambda s="": (print(s), out.append(s))

g = pd.read_csv(f"{V}/combined_2d_ks_results.csv",
                usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"])
g = g.rename(columns={"simulation_id": "run", "age_gyr": "age", "distance_modulus": "dm", "extinction_ebv": "E", "ks_statistic": "ks"})
g["age"] = g.age.round(1)
b = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv")
null = b.ks_statistic.to_numpy()
mu, sd = null.mean(), null.std()
cut = mu + 3 * sd
kde = gaussian_kde(null)
say(f"M15_VCBOX99: {len(g):,} cells, {g.run.nunique()} sets; null KS {mu:.5f} +- {sd:.5f}, strict cut {cut:.5f}")

# 1. KS profile by age
best = g.loc[g.groupby(["run", "age"]).ks.idxmin()]
prof = best.groupby("age").agg(best_ks=("ks", "min"), n_pass=("ks", lambda x: int((x <= cut).sum())))
say("\n1. best KS per age (all sets, whole box) and sets passing the strict cut")
for a, r in prof.iterrows():
    if abs(a * 2 - round(a * 2)) < 1e-6:            # every 0.5 Gyr
        say(f"   {a:5.1f} Gyr  best {r.best_ks:.5f}  ({(r.best_ks - mu) / sd:+5.1f} null sd)  sets passing {int(r.n_pass):4d}")


def post(d, label):
    d = d.loc[d.groupby(["run", "age"]).ks.idxmin()]
    d = d[d.ks <= cut]
    if not len(d):
        say(f"   {label:52s} no cell passes the cut"); return
    w = kde(d.ks.to_numpy())
    w = w / w.sum()
    m = (w * d.age).sum()
    s = np.sqrt((w * (d.age - m) ** 2).sum())
    mdm, mE = (w * d.dm).sum(), (w * d.E).sum()
    say(f"   {label:52s} age {m:5.2f} +- {s:4.2f}  (sets {d.run.nunique():4d}, best KS {d.ks.min():.5f}; "
        f"mu606 {mdm:.3f}, E {mE:.3f}, mu0 {mdm - 2.68 * mE:.3f})")


say("\n2. strict posterior, whole box and with (mu606, E) held fixed")
post(g, "whole box (= the reported fit)")
r0 = g.loc[g.ks.idxmin()]
for label, dm0, e0 in (("held at his Table 7 cell (15.49, 0.080)", 15.49, 0.080),
                       ("held at the literature cell (15.39, 0.101)", 15.39, 0.101),
                       ("held at the literature mu606, E 0.090 (ours)", 15.39, 0.090),
                       ("held at our mu606 15.53, literature E 0.101", 15.53, 0.101),
                       (f"held at our best cell ({r0.dm:.2f}, {r0.E:.3f})", r0.dm, r0.E)):
    post(g[(abs(g.dm - dm0) <= 0.005) & (abs(g.E - e0) <= 0.0055)], label)
say("\n   along the literature E 0.101: mu606 scan")
for dm0 in (15.33, 15.36, 15.39, 15.42, 15.45, 15.49, 15.53, 15.57):
    post(g[(abs(g.dm - dm0) <= 0.005) & (abs(g.E - 0.101) <= 0.0055)], f"mu606 {dm0:.2f}, E 0.101")

say("\n3. implied true modulus mu0 = mu606 - 2.68 E: ours 15.53 - 2.68 x 0.090 = "
    f"{15.53 - 2.68 * 0.090:.3f}; his Table 7 15.49 - 2.68 x 0.08 = {15.49 - 2.68 * 0.08:.3f}; literature 15.119 +- 0.072")
open(os.path.join(HERE, "m15_young_check.txt"), "w").write("\n".join(out) + "\n")
