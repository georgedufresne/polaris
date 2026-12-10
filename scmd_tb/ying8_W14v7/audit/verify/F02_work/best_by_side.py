"""F02 verify: best KS over all runs of the yingiso fits split by cocoef (Ying's var group in his HDF5), vs bootstrap null."""
import json, numpy as np, pandas as pd, h5py
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
for name, d, h5p in [("M15_yingiso", f"{S}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/zenodo_ying2025/M15_MC_iso.h5"),
                     ("NGC4147_yingiso", f"{S}/ying8_W14v7/fits/NGC4147_yingiso_refined", f"{S}/ying8_W14v7/zenodo/NGC4147/NGC4147_MC_iso.h5")]:
    c = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["simulation_id", "ks_statistic", "age_gyr"])
    b = c.loc[c.groupby("simulation_id").ks_statistic.idxmin()].copy()
    h = h5py.File(h5p, "r")
    def co(r):
        g = h[str(r)]["var"]; it = [x.decode() for x in g["block0_items"][:]]; return g["block0_values"][0][it.index("cocoef")]
    b["cocoef"] = [co(r) for r in b.simulation_id]
    bs = json.load(open(f"{d}/bootstrap_summary.json")); mu = bs.get("mean", bs.get("null_mean")); sd = bs.get("std", bs.get("null_std"))
    hi = b.cocoef >= 1
    print(f"{name}: runs hi/lo {hi.sum()}/{(~hi).sum()}; best KS hi {b.ks_statistic[hi].min():.4f}, lo {b.ks_statistic[~hi].min():.4f}; "
          f"median per-run best hi {b.ks_statistic[hi].median():.4f}, lo {b.ks_statistic[~hi].median():.4f}; null {bs}")
    print(f"   lo-half best-run age {b.age_gyr[~hi].iloc[np.argmin(b.ks_statistic[~hi].values)]:.2f}; 10 best lo runs mean age {b[~hi].nsmallest(10,'ks_statistic').age_gyr.mean():.2f}; 10 best hi {b[hi].nsmallest(10,'ks_statistic').age_gyr.mean():.2f}")
