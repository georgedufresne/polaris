"""Minimum KS (any age below the run's limit) inside: whole box, BV21 mu0 +-0.05, Ying T7 mu0 +-0.05, Ying T7 cell; vs strict cut."""
import json, numpy as np, pandas as pd
R = 2.815; S = "/dartfs-hpc/scratch/f007058/scmd_tb"; Y = f"{S}/ying8_W14v7/fits"
md = json.load(open("matched_distance.json"))
T7 = {"M15": (15.49, .08), "M30": (14.81, .03), "M55": (14.03, .10), "NGC4147": (16.48, .01), "NGC6362": (14.69, .06)}
for lab, d, lf, c in [("M15_W_grid", f"{S}/m15_final_W14v7_1000_refined", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", "M15")] + \
        [(f"{c}_W", f"{Y}/{c}_refined", f"{Y}/{c}/age_limits.json", c) for c in ("NGC4147", "NGC6362", "M55", "M30")]:
    r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    lim = {int(k): v for k, v in json.load(open(lf)).items()}; r = r[r.age_gyr < r.simulation_id.map(lim) - 1e-6]
    mu0 = r.distance_modulus - R*r.extinction_ebv; v = md[lab]; mT, eT = T7[c]
    sels = {"box": np.ones(len(r), bool), "BV21": (mu0 - v["mu0_BV21"]).abs() <= .05, "Ying_mu0": (mu0 - v["mu0_YingT7"]).abs() <= .05,
            "Ying_cell": ((r.distance_modulus - mT).abs() <= .03 + 1e-9) & ((r.extinction_ebv - eT).abs() <= .01 + 1e-9)}
    print(lab, f"cut {v['cut']}", "  ".join(f"{k}: min KS {r.ks_statistic[s].min():.4f} (cells {int(s.sum())})" for k, s in sels.items()), flush=True)
