"""F15 verification: independent recomputation of the large-N (M15, 47 Tuc) strict posterior concentration,
and stability of the age vs the cut k, vs shifted/scaled nulls, and vs top-x% runs. Read-only."""
import sys
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
T = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = {
    "M15_D4_box": (f"{T}/m15_final_mc_refined", (15.3, 15.6, 0.08, 9)),
    "M15_W_box": (f"{T}/m15_final_W14v7_1000_refined", (15.3, 15.6, 0.08, 9)),
    "Tuc_D4_D17": (f"{T}/tuc_final_mc_refined", (13.15, 13.45, 0.0, 0.05)),
    "Tuc_W_D17": (f"{T}/tuc_final_W14v7_refined", (13.15, 13.45, 0.0, 0.05)),
}
def weigh(cells, boot, lim):
    c = cells[cells.ks <= lim].copy()
    if c.empty: return c
    c["w"] = gaussian_kde(boot, bw_method="scott")(c.ks.values); c["w"] /= c.w.sum(); return c
def stats(c):
    if c is None or len(c) == 0: return "no cell"
    m = np.sum(c.w * c.age); s = np.sqrt(np.sum(c.w * (c.age - m) ** 2))
    wr = c.groupby("run").w.sum().sort_values(ascending=False)
    return f"{m:6.2f} +- {s:4.2f}  cells {len(c):5d} runs {c.run.nunique():4d} n_eff {1/np.sum(wr**2):6.1f} top5 {wr.iloc[:5].sum():.2f}"
for key, (d, (m0, m1, e0, e1)) in FITS.items():
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    r = r[(r.distance_modulus >= m0 - 1e-9) & (r.distance_modulus <= m1 + 1e-9) & (r.extinction_ebv >= e0 - 1e-9) & (r.extinction_ebv <= e1 + 1e-9)]
    r = r.rename(columns={"ks_statistic": "ks", "simulation_id": "run", "age_gyr": "age"})
    cells = r.loc[r.groupby(["run", "age"]).ks.idxmin()]
    boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv", usecols=["ks_statistic"]).ks_statistic.values
    mu, sd = boot.mean(), boot.std()
    cells = cells.assign(z=(cells.ks - mu) / sd)
    runbest = cells.groupby("run").z.min()
    print(f"\n=== {key}: runs {cells.run.nunique()}, null {mu:.5f} +- {sd:.5f} (n={len(boot)}), best z {runbest.min():.2f}, median run-best z {runbest.median():.2f}")
    for k in (2, 3, 3.5, 4, 5, 6):
        print(f"  strict k={k:<4}: runs passing {(runbest <= k).sum():4d}  ->", stats(weigh(cells, boot, mu + k * sd)))
    c3 = weigh(cells, boot, mu + 3 * sd)
    if len(c3):
        print("  k=3 weight by z band (<2, 2-2.5, 2.5-3):", [round(c3.w[(c3.z >= a) & (c3.z < b)].sum(), 3) for a, b in ((-9, 2), (2, 2.5), (2.5, 3))])
        print("  k=3 per-run (run, weight, best z, ages):")
        g = c3.groupby("run").agg(w=("w", "sum"), z=("z", "min"), ages=("age", lambda a: ",".join(f"{x:.1f}" for x in sorted(a))))
        print(g.sort_values("w", ascending=False).head(8).to_string())
    best = cells.ks.min()
    for name, nb in (("shifted", boot + (best - mu)), ("scaled", boot * best / mu)):
        print(f"  {name:8s}:", stats(weigh(cells, nb, nb.mean() + 3 * nb.std())))
    # top-x% runs by their best KS, equal weight per run's cells within k=3 of its own best?? -> simpler: per-run best-age, equal weight
    rb = cells.loc[cells.groupby("run").ks.idxmin()].sort_values("ks")
    for frac in (0.01, 0.02, 0.05, 0.10, 0.20):
        n = max(1, int(round(frac * len(rb)))); t = rb.iloc[:n]
        print(f"  top {frac:4.0%} runs (n={n:3d}) best-cell age: mean {t.age.mean():6.2f} sd {t.age.std(ddof=0):4.2f}  max z {t.z.max():.2f}")
