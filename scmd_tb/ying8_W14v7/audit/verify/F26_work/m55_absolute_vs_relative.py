"""Which weighting turns Ying's M55 2D-KS file into his Table 7 row (12.22 +- 0.56, mu 14.03, E 0.10)? Compare
(a) relative Gaussian in KS - KS_min, (b) absolute: density of his own M55 null (digitised from Fig. M55_chi2.png)
at each cell's KS, with and without a mean+3sd cut."""
import numpy as np, pandas as pd
d = pd.read_csv("/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M55/utile/M55_2dks_chi2.csv")
d = d[d.chi2 < 1].copy(); d["age"] = d.age / 1000
H = np.loadtxt("m55_null_hist_digitised.txt")
mid = (H[:, 0] + H[:, 1]) / 2; n = H[:, 2]
rs = np.random.RandomState(0)
samp = np.concatenate([rs.uniform(a, b, int(round(c * 2))) for a, b, c in H])  # pseudo-sample from histogram
from scipy.stats import gaussian_kde
kde = gaussian_kde(samp)
m, s = samp.mean(), samp.std()
best = d.chi2.min()
print(f"his M55 file: {len(d)} cells, best KS {best:.5f}; digitised null mean {m:.5f} sd {s:.5f}: best is {(best-m)/s:+.2f} null sd")
print(f"cells with KS <= null mean+3sd ({m+3*s:.5f}): {(d.chi2 <= m+3*s).sum()}; <= null max 0.0190: {(d.chi2<=0.019).sum()}")
def show(lab, w):
    w = np.asarray(w, float); w = w / w.sum(); r = []
    for k in ("age", "dm", "red"):
        mu = np.sum(w * d[k]); sd = np.sqrt(np.sum(w * (d[k] - mu) ** 2)); r.append(f"{k} {mu:.3f}+-{sd:.3f}")
    print(f"  {lab:38s} " + "  ".join(r) + f"  n_eff {1/np.sum(w**2):.0f}")
for sg in (0.0012, 0.002, 0.003, 0.004):
    show(f"relative Gaussian s={sg}", np.exp(-0.5 * ((d.chi2 - best) / sg) ** 2))
dens = kde(d.chi2.values); dens[d.chi2.values > samp.max()] = 0
show("absolute: null KDE density", dens)
show("absolute: KDE density, cut mean+3sd", np.where(d.chi2 <= m + 3 * s, dens, 0))
show("absolute: survival fraction P(null>=KS)", np.array([(samp >= k).mean() for k in d.chi2.values]))
print("published Table 7: 12.22 +- 0.56, mu 14.03, E 0.10")
