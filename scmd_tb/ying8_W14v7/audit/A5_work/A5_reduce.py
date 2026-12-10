#!/usr/bin/env python3
"""A5 statistics audit, step 1: reduce every finished sCMD fit to its per-(run, age) best cell inside the fit's prior box
and age limits, so that the strict posterior (posterior.py weigh: cut, null-KDE density, one cell per (run, age)) can be
recomputed for any cut from a small table.  weigh() cuts first and then keeps the lowest-KS row per (run, age); keeping
the per-(run, age) minimum first gives the same rows (if any row of a (run, age) passes, its minimum does).

  A5_reduce.py KEY            (one fit; KEY from FITS below, or "all")
Writes <scratchpad>/red/<KEY>.csv (run, age, ks, mu, E, source, n_rows) and <KEY>_meta.json.  Read-only on the fits.
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd

S = "/dartfs-hpc/scratch/f007058"
T = f"{S}/scmd_tb"
Y8 = f"{T}/ying8_W14v7/fits"
OUT = os.environ.get("A5_RED", os.path.join(os.path.dirname(os.path.abspath(__file__)), "red"))

# box = (mu_min, mu_max, E_min, E_max) as used for the reported posterior; ying = Ying 2025 Table 7 2D-KS age
FITS = {
    "M15_D4": dict(cl="M15", iso="DSEP4", dir=f"{T}/m15_final_mc_refined", lim=f"{T}/m15_final_mc/m15_age_limits_d4mc.json",
                   var=f"{S}/M15/dsep4/var/varfeh-227.{{run}}", box=(15.3, 15.6, 0.08, 0.15)),
    "M15_D4_grid": dict(cl="M15", iso="DSEP4 whole grid", dir=f"{T}/m15_final_mc_refined",
                        lim=f"{T}/m15_final_mc/m15_age_limits_d4mc.json", var=f"{S}/M15/dsep4/var/varfeh-227.{{run}}",
                        box=(15.3, 15.6, 0.0, 0.12)),
    "M15_W": dict(cl="M15", iso="W", dir=f"{T}/m15_final_W14v7_1000_refined", lim=f"{T}/m15_final_W14v7_1000/m15_age_limits.json",
                  var=f"{S}/emul_W14/gc_v7/m15_1000/var/varfeh-227.{{run}}", box=(15.3, 15.6, 0.08, 0.15)),
    "M15_W_grid": dict(cl="M15", iso="W whole grid", dir=f"{T}/m15_final_W14v7_1000_refined",
                       lim=f"{T}/m15_final_W14v7_1000/m15_age_limits.json",
                       var=f"{S}/emul_W14/gc_v7/m15_1000/var/varfeh-227.{{run}}", box=(15.15, 15.6, 0.0, 0.12)),
    "M15_yi": dict(cl="M15", iso="Ying iso", dir=f"{T}/m15_final_yingiso_refined", lim=f"{S}/M15/iso_ying2025/age_limits_ying.json",
                   var=f"{S}/M15/dsep4/var/varfeh-227.{{run}}", box=(15.3, 15.6, 0.0, 0.12)),
    "M15_yi_yingbox": dict(cl="M15", iso="Ying iso, E>=0.08", dir=f"{T}/m15_final_yingiso_refined",
                           lim=f"{S}/M15/iso_ying2025/age_limits_ying.json", var=f"{S}/M15/dsep4/var/varfeh-227.{{run}}",
                           box=(15.3, 15.6, 0.08, 0.15)),
    "Tuc_D4": dict(cl="47Tuc", iso="DSEP4", dir=f"{T}/tuc_final_mc_refined", lim=f"{T}/tuc_final_mc/tuc_age_limits_d4mc.json",
                   var=f"{T}/tuc_d4v2_build/var/varfeh-077.{{run}}", box=(13.15, 13.45, 0.0, 0.05)),
    "Tuc_W": dict(cl="47Tuc", iso="W", dir=f"{T}/tuc_final_W14v7_refined", lim=f"{T}/tuc_final_W14v7/tuc_age_limits_W14v7.json",
                  var=f"{T}/tuc_d4v2_build/var/varfeh-077.{{run}}", box=(13.15, 13.45, 0.0, 0.05)),
    "NGC4147_W": dict(cl="NGC4147", iso="W", dir=f"{Y8}/NGC4147_refined", lim=f"{Y8}/NGC4147/age_limits.json",
                      var=f"{S}/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{{run}}", box=None),
    "NGC4147_yi": dict(cl="NGC4147", iso="Ying iso", dir=f"{Y8}/NGC4147_yingiso_refined",
                       lim=f"{T}/ying8_W14v7/iso_ying/NGC4147/age_limits_ying.json",
                       var=f"{S}/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{{run}}", box=None),
    "NGC5053_W": dict(cl="NGC5053", iso="W", dir=f"{Y8}/NGC5053_refined", lim=f"{Y8}/NGC5053/age_limits.json",
                      var=f"{S}/emul_W14/gc_v7/ngc5053_1000/var/varfeh-225.{{run}}", box=None),
    "NGC5466_W": dict(cl="NGC5466", iso="W", dir=f"{Y8}/NGC5466_refined", lim=f"{Y8}/NGC5466/age_limits.json",
                      var=f"{S}/emul_W14/gc_v7/ngc5466_1000/var/varfeh-200.{{run}}", box=None),
    "NGC6362_W": dict(cl="NGC6362", iso="W", dir=f"{Y8}/NGC6362_refined", lim=f"{Y8}/NGC6362/age_limits.json",
                      var=f"{S}/emul_W14/gc_v7/ngc6362_1000/var/varfeh-108.{{run}}", box=None),
    "M55_W": dict(cl="M55", iso="W", dir=f"{Y8}/M55_refined", lim=f"{Y8}/M55/age_limits.json",
                  var=f"{S}/emul_W14/gc_v7/m55_1000/var/varfeh-190.{{run}}", box=None),
    "M30_W": dict(cl="M30", iso="W", dir=f"{Y8}/M30_refined", lim=f"{Y8}/M30/age_limits.json",
                  var=f"{S}/emul_W14/gc_v7/m30_1000/var/varfeh-231.{{run}}", box=None),
}
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "n_observed", "source"]


def read_var(pattern, runs):
    rec = []
    for r in runs:
        p = pattern.format(run=r)
        if not os.path.exists(p):
            continue
        v = {"simulation_id": int(r)}
        for line in open(p):
            parts = line.split(None, 1)
            if len(parts) == 2:
                v[parts[1].strip()] = float(parts[0])
        rec.append(v)
    return pd.DataFrame(rec)


def reduce(key):
    f = FITS[key]
    t0 = time.time()
    setup = json.load(open(f"{f['dir']}/setup.json"))
    d = pd.read_csv(f"{f['dir']}/combined_2d_ks_results.csv", usecols=COLS,
                    dtype={"ks_statistic": float, "simulation_id": np.int64, "age_gyr": float,
                           "distance_modulus": float, "extinction_ebv": float, "n_observed": np.int64, "source": str})
    n_all = len(d)
    runs_txt = [int(x) for x in open(f"{f['dir']}/runs.txt").read().split()]
    lim = {int(k): float(v) for k, v in json.load(open(f["lim"])).items()}
    if f["box"] is None:
        (d0, d1, _), (e0, e1, _) = setup["dm_grid"], setup["ebv_grid"]
        box = (round(d0, 3), round(np.arange(*setup["dm_grid"])[-1], 3), round(e0, 4), round(np.arange(*setup["ebv_grid"])[-1], 4))
    else:
        box = f["box"]
    m_box = ((d.distance_modulus >= box[0] - 1e-9) & (d.distance_modulus <= box[1] + 1e-9)
             & (d.extinction_ebv >= box[2] - 1e-9) & (d.extinction_ebv <= box[3] + 1e-9))
    l = d.simulation_id.map(lim)
    m_age = d.age_gyr < l - 1e-6
    m_noage = l.isna()
    info = {"key": key, **{k: v for k, v in f.items() if k != "box"}, "box": list(box), "rows_all": n_all,
            "rows_in_box": int(m_box.sum()), "rows_box_agelim": int((m_box & m_age).sum()),
            "rows_no_age_limit_entry": int(m_noage.sum()),
            "runs_in_csv": int(d.simulation_id.nunique()), "runs_txt": len(runs_txt),
            "runs_in_csv_not_in_runs_txt": int(len(set(d.simulation_id) - set(runs_txt))),
            "n_observed": sorted(int(x) for x in d.n_observed.unique())[:5],
            "unique_E_in_box": int(d.extinction_ebv[m_box].round(4).nunique()),
            "unique_mu_in_box": int(d.distance_modulus[m_box].round(3).nunique()),
            "ages": [float(setup["ages"][0]), float(setup["ages"][-1]), len(setup["ages"])],
            "grid_dm": setup["dm_grid"], "grid_ebv": setup["ebv_grid"]}
    out = {}
    for tag, m in (("agelim", m_box & m_age), ("noagelim", m_box)):
        g = d[m]
        idx = g.groupby(["simulation_id", "age_gyr"]).ks_statistic.idxmin()
        r = g.loc[idx.values, ["simulation_id", "age_gyr", "ks_statistic", "distance_modulus", "extinction_ebv", "source"]]
        r = r.rename(columns={"simulation_id": "run", "age_gyr": "age", "ks_statistic": "ks", "distance_modulus": "mu",
                              "extinction_ebv": "E"})
        r["n_rows"] = g.groupby(["simulation_id", "age_gyr"]).size().values
        out[tag] = r
        r.to_csv(f"{OUT}/{key}{'' if tag == 'agelim' else '_noagelim'}.csv", index=False)
    mc = read_var(f["var"], sorted(out["noagelim"].run.unique()))
    keep = [c for c in ("simulation_id", "FeH", "CMIXLA", "Yprim", "alphafe", "KTTAU", "cocoef", "opalcoef2", "alexcoef") if c in mc]
    mc[keep].to_csv(f"{OUT}/{key}_mc.csv", index=False)
    info["runs_with_var"] = int(len(mc))
    info["seconds"] = round(time.time() - t0, 1)
    json.dump(info, open(f"{OUT}/{key}_meta.json", "w"), indent=1, default=str)
    print(json.dumps(info, default=str))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    keys = list(FITS) if sys.argv[1] == "all" else sys.argv[1:]
    for k in keys:
        reduce(k)
