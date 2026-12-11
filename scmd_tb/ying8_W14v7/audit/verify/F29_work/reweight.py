"""Apply the measured KS change (right - used anchor, same seed; results2/3.csv) as a function of age to M. Ying's full
per-cell 2D-KS table and recompute his published-rule posterior (Gaussian weight in KS - KS_min, s = 0.003)."""
import numpy as np, pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/"
r = pd.concat([pd.read_csv("results2.csv").assign(run=lambda d: np.where(d.cluster == "M55", 23221, 13192)), pd.read_csv("results3.csv")])
p = r.pivot_table(index=["cluster", "run", "age_myr"], columns="anchor", values="ks").dropna()
p["dks"] = p.right - p.used
print(p.round(5).to_string())
FILES = {"NGC5466": "NGC5466/utiles/NGC5466_chi2_2dKS.csv", "M55": "M55/utile/M55_2dks_chi2.csv"}
def post(d, ks):
    w = np.exp(-0.5 * ((ks - ks.min()) / 0.003) ** 2); a = d.age / 1000
    m = (w * a).sum() / w.sum(); return m, np.sqrt((w * (a - m) ** 2).sum() / w.sum()), (w.sum() ** 2 / (w ** 2).sum())
for cl, f in FILES.items():
    d = pd.read_csv(C + f)
    q = p.loc[cl]
    # use cells within 0.006 of each cluster's best (the fit region), one value per run's best-age cell
    pts = q[q.used < q.used.min() + 0.006].reset_index()
    pts = pts.loc[pts.groupby("run").used.idxmin()] if cl == "NGC5466" else pts
    x, y = pts.age_myr.values, pts.dks.values; o = np.argsort(x); x, y = x[o], y[o]
    # 13192 (NGC 5466) and 23221 (M55) contribute several ages: average dks per age
    g = pd.DataFrame(dict(x=x, y=y)).groupby("x").y.mean()
    x, y = g.index.values, g.values
    print(cl, "dKS(age) points:", dict(zip(x, np.round(y, 5))))
    m0 = post(d, d.chi2)
    for lab, dk in (("interp", np.interp(d.age, x, y)), ("linfit", np.polyval(np.polyfit(x, y, 1), d.age))):
        m1 = post(d, d.chi2 + dk)
        print(f"  {cl} {lab}: published-rule age {m0[0]:.2f} +- {m0[1]:.2f} (n_eff {m0[2]:.0f}) -> corrected {m1[0]:.2f} +- {m1[1]:.2f} (n_eff {m1[2]:.0f}); shift {m1[0]-m0[0]:+.2f} Gyr")
