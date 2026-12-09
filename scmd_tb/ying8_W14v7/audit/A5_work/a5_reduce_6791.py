#!/usr/bin/env python3
"""A5 statistics audit: NGC 6791 (old Gaia pipeline) reduced like A5_reduce.py does the GC fits: per (run, age), the
lowest-KS stage-3 row over the whole DM / E(B-V) grid (no refinement, no age limits in that pipeline), for the runs with
KTTAU 0 or 5 (the restriction of scmd_6way_comparison.txt, which reports New 8.534 +- 0.647, W14feh 8.390 +- 0.668).
Read-only on the analysis directories.  Writes red/NGC6791_<leg>.csv, _mc.csv, _meta.json next to this script.
    a5_reduce_6791.py
"""
import json
import os
import time

import numpy as np
import pandas as pd

S = "/dartfs-hpc/scratch/f007058"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "red")
LEGS = {"NGC6791_New": (f"{S}/analysis_noco/combined_2d_ks_results_20261123_101219.csv", f"{S}/analysis_noco/initial_vars.csv"),
        "NGC6791_W14feh": (f"{S}/analysis_W14feh/combined_2d_ks_results_20261123_101258.csv",
                           f"{S}/analysis_W14feh/initial_vars.csv")}
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "n_observed"]

for key, (comb, iv) in LEGS.items():
    t0 = time.time()
    d = pd.read_csv(comb, usecols=COLS)
    mc = pd.read_csv(iv)
    mc["simulation_id"] = mc.pop("file_id").astype(int)
    mc = mc.rename(columns={"He Abundance": "Y"})
    keep = set(mc.simulation_id[mc.KTTAU.isin([0.0, 5.0])])
    n_all, runs_all = len(d), d.simulation_id.nunique()
    d = d[d.simulation_id.isin(keep)]
    idx = d.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()
    r = d.loc[idx.values, ["simulation_id", "age_gyr", "ks_statistic", "distance_modulus", "extinction_ebv"]]
    r = r.rename(columns={"simulation_id": "run", "age_gyr": "age", "ks_statistic": "ks", "distance_modulus": "mu",
                          "extinction_ebv": "E"})
    r["n_rows"] = d.groupby(["simulation_id", "age_gyr"]).size().values
    r["source"] = "grid"
    r.to_csv(f"{OUT}/{key}.csv", index=False)
    mc[mc.simulation_id.isin(set(r.run))][["simulation_id", "FeH", "CMIXLA", "Y", "alphafe", "KTTAU"]].to_csv(
        f"{OUT}/{key}_mc.csv", index=False)
    per_run_ages = r.groupby("run").age.nunique()
    info = {"key": key, "combined": comb, "initial_vars": iv, "rows_all": n_all, "runs_all": runs_all,
            "rows_kttau05": len(d), "runs_kttau05": int(d.simulation_id.nunique()),
            "n_observed": sorted(int(x) for x in d.n_observed.unique())[:5],
            "ages_per_run_min_median_max": [int(per_run_ages.min()), float(per_run_ages.median()), int(per_run_ages.max())],
            "age_range": [float(r.age.min()), float(r.age.max())],
            "mu_range": [float(r.mu.min()), float(r.mu.max())], "E_range": [float(r.E.min()), float(r.E.max())],
            "unique_mu": int(d.distance_modulus.round(3).nunique()), "unique_E": int(d.extinction_ebv.round(4).nunique()),
            "box": [round(float(d.distance_modulus.min()), 3), round(float(d.distance_modulus.max()), 3),
                    round(float(d.extinction_ebv.min()), 4), round(float(d.extinction_ebv.max()), 4)],
            "seconds": round(time.time() - t0, 1)}
    json.dump(info, open(f"{OUT}/{key}_meta.json", "w"), indent=1)
    print(json.dumps(info))
