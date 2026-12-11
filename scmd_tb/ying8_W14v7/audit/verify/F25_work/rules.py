import sys, numpy as np, pandas as pd
def show(d, name, w):
    w=np.asarray(w,float); w/=w.sum(); r=[]
    for k in ("age","dm","red"):
        m=np.sum(w*d[k]); s=np.sqrt(np.sum(w*(d[k]-m)**2)); r.append(f"{k} {m:.3f}+-{s:.3f}")
    print(f"   {name:22s} "+"  ".join(r)+f"  n_eff {1/np.sum(w**2):.0f}")
for fn in sys.argv[1:]:
    d=pd.read_csv(fn); n0=len(d); d=d[d.chi2<1].copy(); d["age"]=d.age/1000
    na=d.groupby("mc_num").age.nunique(); best=d.chi2.min()
    print(f"== {fn}: {n0} cells, {len(d)} stat<1, runs {d.mc_num.nunique()} (complete 41: {(na>=41).sum()}), mu {d.dm.min():.3f}-{d.dm.max():.3f}, E {d.red.min():.3f}-{d.red.max():.3f}, best {best:.4f}")
    print("   corner(max mu, min E) frac %.3f; mu at max %.3f; E at min %.3f" % (np.mean(np.isclose(d.dm,d.dm.max())&np.isclose(d.red,d.red.min())), np.mean(np.isclose(d.dm,d.dm.max())), np.mean(np.isclose(d.red,d.red.min()))))
    print("   best by age: "+" ".join(f"{a:.0f}:{v:.4f}" for a,v in d.groupby("age").chi2.min().items() if abs(a-round(a))<1e-6))
    for s in (0.002,0.003,0.005): show(d,f"sigma {s}",np.exp(-0.5*((d.chi2-best)/s)**2))
    full=d[d.mc_num.isin(na[na>=41].index)]
    if len(full):
        b=full.chi2.min(); show(full,"complete runs s0.003",np.exp(-0.5*((full.chi2-b)/0.003)**2))
