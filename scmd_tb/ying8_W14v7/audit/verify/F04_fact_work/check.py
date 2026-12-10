"""F04 fact check: implied mu0 of every passing M15 DSEP4 cell; KS in BV21/literature windows; sampling density."""
import json, numpy as np, pandas as pd
S="/dartfs-hpc/scratch/f007058/scmd_tb"
d=f"{S}/m15_final_mc_refined"
r=pd.read_csv(f"{d}/combined_2d_ks_results.csv",usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
lim=json.load(open(f"{S}/m15_final_mc/m15_age_limits_d4mc.json")); lim={int(k):v for k,v in lim.items()}
n0=len(r); r=r[r.age_gyr < r.simulation_id.map(lim)-1e-6]
boot=pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
cut=boot.mean()+3*boot.std()
print(f"rows {n0} -> {len(r)} within age limits; null {boot.mean():.5f} +- {boot.std():.5f}; cut {cut:.5f}; n boot {len(boot)}")
mu0BV=5*np.log10(10709)-5; s=5/np.log(10)*0.0955/10.709
print(f"BV21 mu0 {mu0BV:.4f} +- {s:.4f}; Bhardwaj 15.196 +- {np.hypot(0.026,0.039):.4f}")
for R in (2.815,2.615,2.855):
    r["mu0"]=r.distance_modulus-R*r.extinction_ebv
    for tag,box in (("whole",(0.0,0.1205)),("yingbox",(0.08-1e-6,0.1205))):
        p=r[(r.ks_statistic<=cut)&(r.extinction_ebv>=box[0])&(r.extinction_ebv<=box[1])]
        print(f"R {R} {tag}: passing cells {len(p)} runs {p.simulation_id.nunique()}; mu0 min {p.mu0.min():.3f} p1 {p.mu0.quantile(.01):.3f} median {p.mu0.median():.3f} max {p.mu0.max():.3f}; mu {p.distance_modulus.min():.2f}-{p.distance_modulus.max():.2f} E {p.extinction_ebv.min():.3f}-{p.extinction_ebv.max():.3f}; ages {p.age_gyr.min()}-{p.age_gyr.max()}")
R=2.815; r["mu0"]=r.distance_modulus-R*r.extinction_ebv
# KS minimum as function of implied mu0 (bins)
bins=np.arange(15.05,15.40,0.025)
r["b"]=pd.cut(r.mu0,bins)
g=r.groupby("b",observed=True).agg(n=("ks_statistic","size"),minKS=("ks_statistic","min"),units=("simulation_id","nunique"))
print("min KS by implied mu0 bin (whole grid, R 2.815):"); print(g.to_string())
# windows
w=r[(r.mu0-mu0BV).abs()<=0.05]
print(f"BV21 window: {len(w)} cells, min KS {w.ks_statistic.min():.5f}; cells with KS<=cut+0.002: {(w.ks_statistic<=cut+0.002).sum()}; <=cut+0.0035: {(w.ks_statistic<=cut+0.0035).sum()}")
print("E step distribution in window (unique E values count):", w.extinction_ebv.round(3).nunique(), " fine-grid (E not multiple of 0.005) fraction:", np.mean((np.round(w.extinction_ebv*1000)%5)!=0).round(3))
pp=r[r.ks_statistic<=cut]
print("passing cells fine-grid fraction:", np.mean((np.round(pp.extinction_ebv*1000)%5)!=0).round(3))
best=w.nsmallest(5,"ks_statistic")[["simulation_id","age_gyr","distance_modulus","extinction_ebv","mu0","ks_statistic"]]; print(best.to_string())
lw=r[((r.distance_modulus-(mu0BV+2.885*0.10)).abs()<=0.05)&((r.extinction_ebv-1.025*0.10).abs()<=0.015)]
print(f"lit window mu606 {mu0BV+2.885*0.10:.3f} E68 {1.025*0.10:.3f}: {len(lw)} cells, min KS {lw.ks_statistic.min():.5f}")
# Bhardwaj window
bw=r[(r.mu0-15.196).abs()<=0.047]
print(f"Bhardwaj +-1sig window: {len(bw)} cells, min KS {bw.ks_statistic.min():.5f}, passing {(bw.ks_statistic<=cut).sum()}")
# mu0 of the strict posterior weights
for post in ("posterior_strict_yingbox","posterior_strict"):
    pw=pd.read_csv(f"{d}/{post}/posterior_weights.csv")
    cols=[c for c in pw.columns if c in("distance_modulus","extinction_ebv","age_gyr","P_KS_normalized","weight")]
    print(post, list(pw.columns)[:15])
    wcol="P_KS_normalized" if "P_KS_normalized" in pw else pw.columns[-1]
    ww=pw[wcol]/pw[wcol].sum(); m0=pw.distance_modulus-R*pw.extinction_ebv
    print(f"  rows {len(pw)}; weighted mu0 {np.sum(ww*m0):.3f}; min {m0.min():.3f} max {m0.max():.3f}; age {np.sum(ww*pw.age_gyr):.3f}")
