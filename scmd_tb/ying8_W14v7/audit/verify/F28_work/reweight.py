"""F28: M55 [alpha/Fe] prior. Per-alphafe weighted age in our W M55 posteriors, and importance reweighting from the
prior actually sampled (N(0.2,0.1) rounded to the 0.2 grid) to Table 4's N(0.4,0.1) rounded to the same grid."""
import sys
import numpy as np, pandas as pd
from scipy.stats import norm
F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits"
def pgrid(a, m, s=0.1):
    return norm.cdf((a + 0.1 - m) / s) - norm.cdf((a - 0.1 - m) / s)
for fit, var in [("M55_refined", "strict"), ("M55_refined", "scaled"), ("M55_refined", "shifted")]:
    d = pd.read_csv(f"{F}/{fit}/posterior_{var}/posterior_weights.csv",
                    usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized", "alphafe", "FeH"])
    w = d.P_KS_normalized.values
    w = w / w.sum()
    a = d.alphafe.round(2)
    m = np.sum(w * d.age_gyr); s = np.sqrt(np.sum(w * (d.age_gyr - m) ** 2))
    print(f"\n== {fit} {var}: {len(d)} cells, {d.simulation_id.nunique()} runs; age {m:.2f} +- {s:.2f}; "
          f"<afe> {np.sum(w*a):.3f}; <FeH> {np.sum(w*d.FeH):.3f}")
    for g, dd in d.groupby(a):
        ww = w[dd.index]
        if ww.sum() == 0: continue
        mg = np.sum(ww * dd.age_gyr) / ww.sum()
        sg = np.sqrt(np.sum(ww * (dd.age_gyr - mg) ** 2) / ww.sum())
        print(f"   afe {g:+.1f}: runs {dd.simulation_id.nunique():4d} weight {ww.sum():.3f} age {mg:.2f} +- {sg:.2f} "
              f"mu {np.sum(ww*dd.distance_modulus)/ww.sum():.3f} E {np.sum(ww*dd.extinction_ebv)/ww.sum():.3f} FeH {np.sum(ww*dd.FeH)/ww.sum():.3f}")
    r = pgrid(a.values, 0.4) / pgrid(a.values, 0.2)
    w2 = w * r; w2 /= w2.sum()
    m2 = np.sum(w2 * d.age_gyr); s2 = np.sqrt(np.sum(w2 * (d.age_gyr - m2) ** 2))
    # effective number of runs
    rw = pd.Series(w2).groupby(d.simulation_id.values).sum()
    ess = 1 / np.sum(rw ** 2)
    rw0 = pd.Series(w).groupby(d.simulation_id.values).sum(); ess0 = 1 / np.sum(rw0 ** 2)
    print(f"   reweighted to N(0.4,0.1): age {m2:.2f} +- {s2:.2f} (shift {m2-m:+.2f}); <afe> {np.sum(w2*a):.3f}; "
          f"<FeH> {np.sum(w2*d.FeH):.3f}; ESS runs {ess:.1f} (was {ess0:.1f})")
