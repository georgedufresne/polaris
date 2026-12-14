#!/usr/bin/env python3
"""lit_fits copy of ../ying8_statistics.py (2026-12-11; only change: env LIT_VAR overrides the var-file template).
Posteriors of one cluster's refined W v7 grid (copy of ../m15_final_W14v7_1000/m15f_statistics_1000.py, the cluster's
values read from its setup.json instead of written in):

  strict   KS <= bootstrap mean + 3 sigma, weights = null KDE at KS (the NGC 6791 rule)
  shifted  null moved so its mean is the best fit's KS
  scaled   null multiplied by best KS / null mean

The grid is Ying's prior box (Table 4), so there is no separate box variant. Writes posterior_<variant>/ in the grid
directory and prints the tables.
    ying8_statistics.py REFINED_DIR CLUSTER"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_grid_d4/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

G, CL = sys.argv[1].rstrip("/"), sys.argv[2]
KEY = {"M15": ("m15", "-227"), "47Tuc": ("47tuc", "-077"), "M30": ("m30", "-231"), "M55": ("m55", "-190"), "NGC4147": ("ngc4147", "-182"), "NGC5053": ("ngc5053", "-225"),
       "NGC5466": ("ngc5466", "-200"), "NGC6362": ("ngc6362", "-108")}[CL]
VAR = f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/{KEY[0]}_1000/var/varfeh{KEY[1]}.{{run}}"
VAR = os.environ.get("LIT_VAR", VAR)   # lit_fits: M55A reads the alpha-corrected sets (m55a_1000)
S = json.load(open(f"{G}/setup.json"))
lim = {int(k): v for k, v in json.load(open(os.environ["TUC_AGE_LIMITS"])).items()}
rows = pd.read_csv(f"{G}/combined_2d_ks_results.csv")
rows = rows[rows.age_gyr < rows.simulation_id.map(lim) - 1e-6]
boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
mc = P.read_mc_inputs(VAR, sorted(rows.simulation_id.unique()))
feh0 = mc.FeH.mean() if "FeH" in mc else -2.0
bins = P.BINS["47tuc"]()
(d0, d1, _), (e0, e1, _) = S["dm_grid"], S["ebv_grid"]
for k, (a, b, st) in {"age": (7.95, 17.15, 0.1), "feh": (round(feh0 - 0.605, 3), round(feh0 + 0.615, 3), 0.02),
                      "dm": (d0 - 0.005, d1 + 0.01, 0.01), "ebv": (e0 - 0.0025, e1 + 0.0026, 0.005)}.items():
    e = np.arange(a, b, st)
    bins[k] = {"edges": e, "centers": (e[:-1] + e[1:]) / 2}
mu, sd = boot.mean(), boot.std()
best = rows.ks_statistic.min()
cell = json.load(open(f"{G}/bootstrap/cell.json"))
print(f"{CL}: bootstrap null ({len(boot):,} realisations of run {cell['simulation_id']}, {cell['age_gyr']} Gyr, "
      f"mu {cell['distance_modulus']}, E(606-814) {cell['extinction_ebv']}):")
print(f"  mean {mu:.5f}  std {sd:.5f}  median {np.median(boot):.5f}  99.9% {np.percentile(boot, 99.9):.5f}  "
      f"max {boot.max():.5f}  3 sigma {mu + 3 * sd:.5f}")
best_run = rows.loc[rows.groupby("simulation_id").ks_statistic.idxmin()]
print(f"  best fit KS {best:.5f} = {(best - mu) / sd:.1f} sigma above the null mean; rows with KS <= 3 sigma: "
      f"{(rows.ks_statistic <= mu + 3 * sd).sum()} of {len(rows)}; runs {rows.simulation_id.nunique()}")
b = rows.loc[rows.ks_statistic.idxmin()]
print(f"  best cell: run {int(b.simulation_id)}, {b.age_gyr:.1f} Gyr, mu {b.distance_modulus:.3f}, E {b.extinction_ebv:.3f}")
per_age = rows.loc[rows.groupby("age_gyr").ks_statistic.idxmin()].set_index("age_gyr")
print("  best fit per age (sigma above null): " + ", ".join(
    f"{a:.0f}: {(per_age.ks_statistic.get(a, np.nan) - mu) / sd:.1f}" for a in np.arange(8.0, 17.01, 1.0)))

variants = {"strict": boot, "shifted": boot + (best - mu), "scaled": boot * (best / mu)}
for name, null in variants.items():
    cut = null.mean() + 3 * null.std()
    w = P.weigh(rows, null, cut)
    print(f"\n[{name}] cut KS <= {cut:.5f}: {(rows.ks_statistic <= cut).sum()} rows, "
          f"{len(w)} (run, age) cells from {w.simulation_id.nunique() if len(w) else 0} runs carry weight")
    if w.empty or not np.isfinite(w.P_KS_normalized).all():
        print("  no posterior")
        continue
    post = P.posteriors(w, mc, bins)
    tab = P.summary_table(post, w)
    d = f"{G}/posterior_{name}"
    os.makedirs(d, exist_ok=True)
    tab.to_csv(f"{d}/posterior_summary.csv", index=False)
    w.merge(mc, on="simulation_id", how="left").to_csv(f"{d}/posterior_weights.csv", index=False)
    for k, (c, h, _) in post.items():
        pd.DataFrame({"center": c, "probability": h}).to_csv(f"{d}/hist_{k}.csv", index=False)
    P.plot(post, f"{d}/posteriors.png", f"{CL} sCMD posteriors (W v1.4, 1000 sets), {name} null: KS <= {cut:.4f}, "
           f"{len(w)} cells, {w.simulation_id.nunique()} runs", "E(F606W-F814W)")
    print(tab.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
