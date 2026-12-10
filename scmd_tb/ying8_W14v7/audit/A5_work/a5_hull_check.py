#!/usr/bin/env python3
"""A5 statistics audit: at each fit's best cell, the fraction of observed fit stars outside the convex hull of an N-star
sCMD (where stats.ks_2d sets the sCMD ECDF to 0, giving |diff| = observed ECDF, up to ~0.94), and the KS at q = 95 with
those stars counted (ours) vs masked out (as Ying's code, vorbin_chi2.py:609).  3 seeds per cell (CRN seed + 2).
Read-only; uses each fit's own setup.json and the frozen code.
    a5_hull_check.py KEY [KEY ...] -> hull_check.csv (appended)
"""
import json, os, sys, time
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from isochronetoolbox.scmd import Setup, context
from isochronetoolbox.scmd.pipeline import _window
from isochronetoolbox.scmd.stats import rank2d
W = os.path.dirname(os.path.abspath(__file__))
spec = __import__("importlib.util").util.spec_from_file_location("a5s", f"{W}/a5_stats.py")
a5s = __import__("importlib.util").util.module_from_spec(spec); spec.loader.exec_module(a5s)
for key in sys.argv[1:]:
    t0 = time.time()
    d = a5s.FITS[key][2]
    S = Setup(**{k: v for k, v in json.load(open(f"{d}/setup.json")).items() if k in Setup.__dataclass_fields__})
    ctx = context(S)
    obs, oc = ctx.obs3, ctx.obs3_cdf
    red = pd.read_csv(f"{W}/red/{key}.csv")
    b = red.loc[red.ks.idxmin()]
    _, make = ctx.model(int(b.run), float(b.age))
    for s in range(3):
        p = ctx.points(make(np.random.RandomState(S.crn_seed + s), float(b.mu), float(b.E)))
        p = p[_window(p, S.ks_window)]
        v = LinearNDInterpolator(p, rank2d(p) / len(p), fill_value=np.nan)(obs)
        out = np.isnan(v)
        dfull = np.abs(oc - np.nan_to_num(v, nan=0.0))
        dm = np.abs(oc[~out] - v[~out])
        # where are the outside stars: median observed ECDF of them, and colour/mag offsets from the obs median
        row = {"key": key, "seed": S.crn_seed + s, "run": int(b.run), "age": float(b.age), "mu": float(b.mu), "E": float(b.E),
               "N_obs": len(obs), "N_sim": len(p), "ks_grid": float(b.ks), "frac_out": float(out.mean()),
               "ks95_ours": float(np.percentile(dfull, 95)), "ks95_masked": float(np.percentile(dm, 95)),
               "ks99_masked": float(np.percentile(dm, 99)), "max_masked": float(dm.max()),
               "out_median_obs_ecdf": float(np.median(oc[out])) if out.any() else np.nan,
               "out_frac_with_diff_gt_0.1": float((oc[out] > 0.1).mean()) if out.any() else np.nan}
        pd.DataFrame([row]).to_csv(f"{W}/hull_check.csv", mode="a", header=not os.path.exists(f"{W}/hull_check.csv"), index=False)
        print(row, flush=True)
    print(key, f"{time.time() - t0:.0f} s", flush=True)
