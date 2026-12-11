"""Per-run best-fit (min KS) age in the M15 DSEP4 and W fits vs the per-run W-DSEP4 gap offset at 13.4 Gyr (gapcheck_M15.csv)."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
G = pd.read_csv(f"{S}/ying8_W14v7/audit/verify/F11_work/gapcheck_M15.csv")
uc = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
out = {}
for lab, d in (("D", "m15_final_mc_refined"), ("W", "m15_final_W14v7_1000_refined")):
    R = pd.read_csv(f"{S}/{d}/combined_2d_ks_results.csv", usecols=uc)
    R["run"] = R.simulation_id.astype(str).str.extract(r"(\d{5})")[0].astype(float)
    R = R[R.run.isin(G.run)]
    for box, sel in (("all", np.ones(len(R), bool)), ("ybox", (R.distance_modulus >= 15.3 - 1e-9) & (R.distance_modulus <= 15.6 + 1e-9) & (R.extinction_ebv >= 0.08 - 1e-9))):
        b = R[sel].sort_values("ks_statistic").groupby("run").head(1).set_index("run")
        out[(lab, box)] = b
for box in ("all", "ybox"):
    D, W = out[("D", box)], out[("W", box)]
    m = G.set_index("run").join(D.age_gyr.rename("aD")).join(W.age_gyr.rename("aW")).join(D.ks_statistic.rename("kD")).join(W.ks_statistic.rename("kW")).dropna(subset=["aD", "aW"])
    dg = 1000 * (m["W13.4_gap"] - m["D13.4_gap"]); da = m.aW - m.aD
    print(f"{box}: n={len(m)} median age W {m.aW.median():.2f} D4 {m.aD.median():.2f}, median dAge {da.median():+.2f} Gyr; "
          f"Spearman(dAge, dgap)={spearmanr(da, dg)[0]:+.2f}, (dAge, dTO_c)={spearmanr(da, 1000*(m['W13.4_TO_c']-m['D13.4_TO_c']))[0]:+.2f}, "
          f"(dAge, dMS05)={spearmanr(da, 1000*(m['W13.4_M05']-m['D13.4_M05']))[0]:+.2f}; slope dAge/dgap {np.polyfit(dg, da, 1)[0]*1000:+.1f} Gyr/0.1mag ... per mmag {np.polyfit(dg, da, 1)[0]:+.4f}")
    print(f"   median KS W {m.kW.median():.4f} D4 {m.kD.median():.4f}")
