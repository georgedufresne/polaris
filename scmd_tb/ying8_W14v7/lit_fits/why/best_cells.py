"""Best cells per age (min KS over runs, mu, E) of the production W fits M30, M55 (and the null) -> best_cells_<CL>.csv/.txt"""
import sys, json, numpy as np, pandas as pd
F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits"
for CL in sys.argv[1:]:
    d = pd.read_csv(f"{F}/{CL}_refined/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "source"])
    b = json.load(open(f"{F}/{CL}_refined/bootstrap_summary.json")); nm, ns = b["ks_mean"], b["ks_std"]
    d["z"] = (d.ks_statistic - nm) / ns
    i = d.groupby("age_gyr").ks_statistic.idxmin(); best = d.loc[i].sort_values("age_gyr")
    best.to_csv(f"best_cells_{CL}.csv", index=False)
    # per-age best 5 distinct runs
    top = d.sort_values("ks_statistic").groupby(["age_gyr", "simulation_id"]).head(1).groupby("age_gyr").head(5).sort_values(["age_gyr", "ks_statistic"])
    top.to_csv(f"best5_{CL}.csv", index=False)
    L = [f"{CL}: null mean {nm:.5f} sd {ns:.5f} (n {b['n']}, at {b['simulation_id']} {b['age_gyr']} {b['distance_modulus']} {b['extinction_ebv']}); {len(d)} rows; sources {d.source.value_counts().to_dict()}",
         " age  best KS   z    run    mu     E  | n cells passing (z<=3) / runs passing"]
    for _, r in best.iterrows():
        s = d[(d.age_gyr == r.age_gyr) & (d.z <= 3)]
        L.append(f" {r.age_gyr:4.1f} {r.ks_statistic:.5f} {r.z:+5.2f} {int(r.simulation_id)} {r.distance_modulus:.3f} {r.extinction_ebv:.3f} | {len(s)} / {s.simulation_id.nunique()}")
    open(f"best_cells_{CL}.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
