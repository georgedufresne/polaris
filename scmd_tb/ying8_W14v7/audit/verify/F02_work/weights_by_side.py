"""F02 verify: strict-posterior weight, age mean/sd and best KS split by cocoef >= 1 / < 1 in our fits."""
import numpy as np, pandas as pd
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
fits = {"M15_yingiso": f"{S}/m15_final_yingiso_refined", "NGC4147_yingiso": f"{S}/ying8_W14v7/fits/NGC4147_yingiso_refined",
        "M15_DSEP4": f"{S}/m15_final_mc_refined", "M15_W": f"{S}/m15_final_W14v7_1000_refined", "Tuc_DSEP4": f"{S}/tuc_final_mc_refined",
        **{f"{c}_W": f"{S}/ying8_W14v7/fits/{c}_refined" for c in ["NGC4147", "NGC5053", "NGC5466", "NGC6362", "M55", "M30"]}}
for name, d in fits.items():
    try: w = pd.read_csv(f"{d}/posterior_strict/posterior_weights.csv", usecols=["simulation_id", "age_gyr", "ks_statistic", "P_KS_normalized", "cocoef"])
    except Exception as e: print(name, "skip", e); continue
    c = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["simulation_id", "ks_statistic"])
    runs = w.drop_duplicates("simulation_id")[["simulation_id", "cocoef"]]
    best = c.groupby("simulation_id").ks_statistic.min().reset_index().merge(runs, on="simulation_id", how="inner")
    W = w.P_KS_normalized / w.P_KS_normalized.sum(); hi = w.cocoef >= 1
    def m(s):
        ww = W[s]; return (np.sum(ww * w.age_gyr[s]) / ww.sum(), np.sqrt(np.sum(ww * (w.age_gyr[s] - np.sum(ww * w.age_gyr[s]) / ww.sum()) ** 2) / ww.sum())) if ww.sum() > 0 else (np.nan, np.nan)
    a, ah = m(slice(None)), m(hi)
    bh, bl = best.ks_statistic[best.cocoef >= 1].min(), best.ks_statistic[best.cocoef < 1].min()
    print(f"{name:16s} w(cocoef>=1) {W[hi].sum():.3f}  runs w>0 {w.simulation_id[W>0].nunique():4d} (hi {w.simulation_id[(W>0)&hi].nunique()})  "
          f"age all {a[0]:.2f}+-{a[1]:.2f}  hi-only {ah[0]:.2f}+-{ah[1]:.2f}  best KS hi/lo {bh:.4f}/{bl:.4f}  (runs hi/lo {np.sum(best.cocoef>=1)}/{np.sum(best.cocoef<1)})")
