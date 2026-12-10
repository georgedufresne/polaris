#!/usr/bin/env python3
"""A2 audit: summarise age_impact.csv.  Per fit and age: paired KS difference (alt alpha - alpha used) on the
independent seed (crn_seed+7; seed 0 is the production seed on which the cells were selected, so its alpha-used KS is
biased low), mean +- s.e. over the cells; per alpha the mean seed-7 KS per age and the age of its minimum (parabola
through the lowest point and its neighbours); the strict-cut pass fraction per age (seed 7)."""
import json, sys
import numpy as np, pandas as pd

r = pd.read_csv("age_impact.csv")
cuts = {}
for lab, g in r.groupby("label", sort=False):
    used = g.alpha.iloc[0]   # first alpha listed = alpha used (run_age_impact2.sh order)
    s7 = g[g.seed == 7]
    piv = s7.pivot_table(index=["age", "run", "mu", "E"], columns="alpha", values="ks")
    print(f"\n[{lab}] alpha used {used}; cells per age {piv.groupby(level=0).size().to_dict()}")
    rows = []
    for age, p in piv.groupby(level=0):
        d = {"age": age}
        for a in p.columns:
            d[f"KS{a:+.2f}"] = p[a].mean()
            if a != used:
                dd = p[a] - p[used]
                d[f"d{a:+.2f}"] = dd.mean(); d[f"se{a:+.2f}"] = dd.std(ddof=1) / np.sqrt(len(dd))
        rows.append(d)
    t = pd.DataFrame(rows).set_index("age")
    print(t.to_string(float_format=lambda v: f"{v:.4f}"))
    # age of the minimum of the mean seed-7 KS per alpha
    out = []
    for a in piv.columns:
        m = t[f"KS{a:+.2f}"]
        ages = m.index.values; k = int(np.argmin(m.values))
        if 0 < k < len(ages) - 1:
            x, y = ages[k - 1:k + 2], m.values[k - 1:k + 2]
            c = np.polyfit(x, y, 2); amin = -c[1] / (2 * c[0]) if c[0] > 0 else ages[k]
        else:
            amin = ages[k]
        out.append(f"alpha {a:+.2f}: min mean-KS age {amin:.2f} (grid point {ages[k]})")
    print("  " + "; ".join(out))
    # slope of the paired difference with age (does the alt alpha favour older or younger ages?)
    for a in piv.columns:
        if a == used:
            continue
        dd = (piv[a] - piv[used]).reset_index()
        dd = dd[np.isfinite(dd[0])]
        good = t.index[t[f"KS{used:+.2f}"] <= t[f"KS{used:+.2f}"].min() + 0.01]   # ages near the minimum only
        dd = dd[dd.age.isin(good)]
        if dd.age.nunique() < 2:
            continue
        c, cov = np.polyfit(dd.age, dd[0], 1, cov=True)
        print(f"  d(KS{a:+.2f} - KS{used:+.2f})/d(age) = {c[0]*1e3:+.2f} +- {np.sqrt(cov[0,0])*1e3:.2f} x1e-3 per Gyr (ages {list(good)})")
