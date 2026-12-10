import json, pandas as pd, numpy as np
B="/dartfs-hpc/scratch/f007058/scmd_tb"
for k,d in [("M55",f"{B}/ying8_W14v7/fits/M55_refined"),("M30",f"{B}/ying8_W14v7/fits/M30_refined"),("M15Wgrid",f"{B}/m15_final_W14v7_1000_refined"),("NGC4147W",f"{B}/ying8_W14v7/fits/NGC4147_refined"),("NGC6362W",f"{B}/ying8_W14v7/fits/NGC6362_refined")]:
    c=pd.read_csv(f"{d}/combined_2d_ks_results.csv",usecols=["ks_statistic","age_gyr"]); bs=json.load(open(f"{d}/bootstrap_summary.json"))
    p=c.groupby(c.age_gyr.round(1)).ks_statistic.min(); z=(p-bs["ks_mean"])/bs["ks_std"]
    print(k, " ".join(f"{a:g}:{v:.2f}" for a,v in z.items() if abs(a*2-round(a*2))<1e-6))
