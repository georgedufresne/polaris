import glob, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
A="/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work"
F="/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/fits"
fits={"NGC4147_W":"NGC4147_refined","NGC4147_yi":"NGC4147_yingiso_refined","NGC5053_W":"NGC5053_refined","NGC5466_W":"NGC5466_refined","NGC6362_W":"NGC6362_refined","M55_W":"M55_refined","M30_W":"M30_refined"}
summ=pd.read_csv("seedtest_summary.csv").set_index("key")
def strict(red,boot,kde,k,shift=0.0):
    m0,s0=boot.mean(),boot.std(); ks=red.ks+shift*s0
    g=red[ks<=m0+k*s0]
    if g.empty: return np.nan,np.nan,0
    w=kde(ks[g.index].values); w/=w.sum()
    mu=(w*g.age).sum(); return mu,np.sqrt((w*(g.age-mu)**2).sum()),g.run.nunique()
rows=[]
for key,d in fits.items():
    red=pd.read_csv(f"{A}/red/{key}.csv"); boot=pd.read_csv(f"{F}/{d}/bootstrap_2d_ks_results.csv",usecols=["ks_statistic"]).ks_statistic.values
    kde=gaussian_kde(boot)
    r={"key":key}
    for k in [1,1.5,2,2.5,3]: a,s,n=strict(red,boot,kde,k); r[f"k{k}"]=f"{a:.2f}+-{s:.2f} ({n})"
    for lab in ["A","D"]:
        if key in summ.index:
            b=summ.loc[key,f"{lab}_shift_nullsd" if lab=="A" else "D_shift_nullsd_mean"]
            a,s,n=strict(red,boot,kde,3,shift=b); r[f"shift{lab}={b:.2f}"]=f"{a:.2f}+-{s:.2f} ({n})"
            r[f"bias_{lab}"]=round(b,2); r[f"age_shift{lab}"]=f"{a:.2f}"
    rows.append(r); print(r,flush=True)
pd.DataFrame(rows).to_csv("ages_vs_cut.csv",index=False)
# ks_noise_4147 check
for fit in ["NGC4147","NGC4147_yingiso"]:
    x=pd.concat([pd.read_csv(f) for f in glob.glob(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/tests/ks_noise/{fit}_[0-9]*.csv")])
    g=x.groupby(["age","simulation_id"]).agg(grid=("ks_grid","first"),m=("ks","mean"),sd=("ks","std"))
    dd=g.grid-g.m; print(fit,"cells",len(g),"median grid-mean",round(dd.median(),4),"mean",round(dd.mean(),4),"median seed sd",round(g.sd.median(),4))
    lo=g[g.grid<0.0154+3*0.0053]; print("  cells with grid KS below cut:",len(lo),"median grid-mean",round((lo.grid-lo.m).median(),4))
