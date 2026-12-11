"""Prior variants with the Lengen half-split removed from sd_mu0 (conditional-on-ladder priors)."""
import json, sys, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
HALF = {"NGC4147": 0.027, "NGC5053": 0.064, "NGC5466": 0.062}
for CL in HALF:
    core = json.load(open(f"{E8}/lit_boxes/S1_scripts/boxes_core.json"))[CL]
    G = f"{E8}/fits/{CL}_refined"
    lim = {int(k): v for k, v in json.load(open(f"{E8}/fits/{CL}/age_limits.json")).items()}
    d = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
    d = d[(d.age_gyr < d.simulation_id.map(lim) - 1e-6) & d.simulation_id.isin(set(int(x) for x in open(f"{G}/runs.txt").read().split()))]
    b = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = b.mean(), b.std()
    x = d[d.ks_statistic <= m0 + 3*s0].copy(); x["f"] = gaussian_kde(b)(x.ks_statistic.values)
    res = {}
    for lab, c in (("noL", core["m_noL"]), ("adopted", core["mu0"]), ("all", core["m_all"])):
        for sdlab, sd in (("sd_full", core["mu0_sd"]), ("sd_no_half", np.sqrt(core["mu0_sd"]**2 - HALF[CL]**2))):
            s = x.f*np.exp(-0.5*((x.distance_modulus-2.68*x.extinction_ebv-c)/sd)**2 - 0.5*((x.extinction_ebv-core["E68"])/core["E68_sd"])**2)
            w = x.assign(s=s).groupby(["simulation_id","age_gyr"]).s.max().reset_index()
            res[f"{lab}/{sdlab} ({sd:.3f})"] = round(float(np.sum(w.s*w.age_gyr)/w.s.sum()), 3)
    print(CL, res)
