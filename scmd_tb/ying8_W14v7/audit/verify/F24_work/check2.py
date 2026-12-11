"""F24 verification: 47 Tuc 2D-KS (outchi2, 38,264 cells) vs Voronoi file; subset-bias tests."""
import numpy as np, pandas as pd
C="/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/47Tuc"
k=pd.read_csv("../../A8_work/tuc_outchi2_2dks.csv"); k["age"]/=1000
v=pd.read_csv(C+"/utiles/47Tuc_vorbin_chi2.csv"); v=v[v.chi2<1e9]; v["age"]/=1000
def rule(d,s,lab):
    b=d.chi2.min(); w=np.exp(-0.5*((d.chi2-b)/s)**2); w/=w.sum()
    out=[]
    for c in ("age","dm","red"):
        m=(w*d[c]).sum(); sd=np.sqrt((w*(d[c]-m)**2).sum()); out.append(f"{c} {m:.3f}+-{sd:.3f}")
    print(f"  {lab:40s} s={s:<7g}"+"  ".join(out)+f"  n_eff {1/(w**2).sum():.0f}")
print("cells per integer age (2D KS):", {a:int(n) for a,n in k.groupby('age').size().items() if abs(a-round(a))<1e-6})
print("runs per integer age (2D KS):", {a:int(n) for a,n in k.groupby('age').mc_num.nunique().items() if abs(a-round(a))<1e-6})
print("== 2D KS, all cells"); [rule(k,s,"all") for s in (0.002,0.003,0.005)]
na=k.groupby("mc_num").age.nunique(); full=k[k.mc_num.isin(na[na==51].index)]
print("== 2D KS, 102 complete runs only (own best)"); [rule(full,s,"complete") for s in (0.002,0.003,0.005)]
print("   best KS by age, complete runs:", " ".join(f"{a:.0f}:{x:.4f}" for a,x in full.groupby('age').chi2.min().items() if abs(a-round(a))<1e-6))
# age-matched: runs that have all ages 10-15
key=set(zip((k.age*1000).round().astype(int),k.mc_num))
vv=v.copy(); vv["key"]=list(zip((vv.age*1000).round().astype(int),vv.mc_num))
vs=vv[vv.key.isin(key)]
print(f"== Voronoi, all {len(v)} cells"); [rule(v,s,"vor all") for s in (0.002,0.003,0.005,0.0142)]
print(f"== Voronoi restricted to the {len(vs)} (run,age) cells present in 2D-KS outchi2"); [rule(vs,s,"vor same cells") for s in (0.003,0.005,0.0142)]
print("   Voronoi best by age, same cells:", " ".join(f"{a:.0f}:{x:.4f}" for a,x in vs.groupby('age').chi2.min().items() if abs(a-round(a))<1e-6))
m=pd.merge(k,v,on=["age","mc_num"],suffixes=("_ks","_vor"))
print("merged cells",len(m),"Spearman KS vs Vor:",m[["chi2_ks","chi2_vor"]].corr("spearman").iloc[0,1].round(3),
      " dm corr", np.corrcoef(m.dm_ks,m.dm_vor)[0,1].round(3))
# per-age medians of per-run min-over-age? show age of min KS per complete run
am=full.loc[full.groupby("mc_num").chi2.idxmin()].age
print("complete runs: age of each run's best KS: median",am.median(),"quartiles",am.quantile([.25,.75]).tolist())
fv=v[v.mc_num.isin(full.mc_num.unique())]; amv=fv.loc[fv.groupby("mc_num").chi2.idxmin()].age
print("same runs in Voronoi: age of each run's best: median",amv.median(),"quartiles",amv.quantile([.25,.75]).tolist(), "n",fv.mc_num.nunique())
