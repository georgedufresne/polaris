import numpy as np, pandas as pd
d = pd.read_csv("/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/utile/M15_chi2_simple_iso_wide.csv"); d["age"] = d.age / 1000
print(len(d), d.mc_num.nunique(), "ages", d.age.min(), d.age.max(), "dm %.3f-%.3f red %.3f-%.3f" % (d.dm.min(), d.dm.max(), d.red.min(), d.red.max()))
print("stat quantiles", np.round(d.chi2.quantile([0, .001, .01]).values, 5))
for s in (0.001, 0.003, 0.01, 0.03):
    w = np.exp(-0.5 * ((d.chi2 - d.chi2.min()) / s) ** 2); w /= w.sum(); m = np.sum(w * d.age)
    print(f"sigma {s}: age {m:.2f}+-{np.sqrt(np.sum(w*(d.age-m)**2)):.2f} dm {np.sum(w*d.dm):.3f} red {np.sum(w*d.red):.3f} Neff {1/np.sum(w**2):.0f}")
p = d.groupby(d.age.round(1)).chi2.min(); print({a: round(v, 4) for a, v in p.items() if abs(a - round(a)) < 1e-6})
