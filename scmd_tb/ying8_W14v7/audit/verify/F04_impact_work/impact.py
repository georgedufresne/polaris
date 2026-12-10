"""F04 impact: DSEP4 M15 age vs implied mu0; relaxed-cut + Gaussian mu0 prior; grid-floor check."""
import json, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
S="/dartfs-hpc/scratch/f007058/scmd_tb"
R=2.815; BV=15.1487
for name,d,limf in (("DSEP4",f"{S}/m15_final_mc_refined",f"{S}/m15_final_mc/m15_age_limits_d4mc.json"),
                    ("yingiso",f"{S}/m15_final_yingiso_refined",f"/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json")):
    r=pd.read_csv(f"{d}/combined_2d_ks_results.csv",usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
    try:
        lim=json.load(open(limf)); lim={int(k):v for k,v in lim.items()}
        r=r[r.age_gyr < r.simulation_id.map(lim).fillna(99)-1e-6]
    except Exception as e: print("no limits",e)
    boot=pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    cut=boot.mean()+3*boot.std(); kde=gaussian_kde(boot)
    r["mu0"]=r.distance_modulus-R*r.extinction_ebv
    print(f"== {name}: cut {cut:.5f} global min KS {r.ks_statistic.min():.5f} (null mean {boot.mean():.5f})")
    # best KS per mu0 bin, with age of best cell, and E range
    bins=np.arange(15.10,15.40,0.025); r["b"]=pd.cut(r.mu0,bins)
    rows=[]
    for b,g in r.groupby("b",observed=True):
        i=g.ks_statistic.idxmin(); near=g[g.ks_statistic<=g.ks_statistic.min()+0.002]
        rows.append((str(b),round(g.ks_statistic.min(),5),g.loc[i,"age_gyr"],round(g.loc[i,"extinction_ebv"],3),round(near.age_gyr.median(),2),len(near)))
    print(pd.DataFrame(rows,columns=["mu0bin","minKS","age_best","E_best","age_med_within0.002","n"]).to_string(index=False))
    for relax in (0.0,0.002,0.0035):
        p=r[r.ks_statistic<=cut+relax].copy()
        if len(p)==0: continue
        w=kde(p.ks_statistic.values); w=np.clip(w,0,None)
        for prior in (None,0.05,0.03):
            ww=w*(1 if prior is None else np.exp(-0.5*((p.mu0-BV)/np.hypot(prior,0.019))**2))
            if ww.sum()<=0: print(f"  relax {relax} prior {prior}: zero weight"); continue
            ww=ww/ww.sum(); m=np.sum(ww*p.age_gyr); s=np.sqrt(np.sum(ww*(p.age_gyr-m)**2))
            print(f"  cut+{relax:.4f} ({len(p)} cells, {p.simulation_id.nunique()} runs) prior sd {prior}: age {m:.2f} +- {s:.2f}; mu0 {np.sum(ww*p.mu0):.3f}; E {np.sum(ww*p.extinction_ebv):.3f}; neff {1/np.sum(ww**2):.1f}")
    # mu0-E trend among near-passing cells (grid-floor question)
    p=r[r.ks_statistic<=cut+0.002]
    c=np.polyfit(p.extinction_ebv,p.mu0,1); ca=np.polyfit(p.mu0,p.age_gyr,1)
    print(f"  near-passing (cut+0.002): mu0 = {c[1]:.3f} + {c[0]:.3f} E  (E {p.extinction_ebv.min():.3f}-{p.extinction_ebv.max():.3f}); dage/dmu0 = {ca[0]:.1f} Gyr/mag")
    lowE=p[p.extinction_ebv<0.04]; print(f"  near-passing with E<0.04: {len(lowE)} cells, mu0 {lowE.mu0.min() if len(lowE) else np.nan:.3f}-{lowE.mu0.max() if len(lowE) else np.nan:.3f}, mu {lowE.distance_modulus.min() if len(lowE) else np.nan}")
