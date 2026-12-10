# F03 impact check: independent re-derivation of his NGC 5053 posterior from both his files,
# plus completeness of the 2D-KS combine (outchi2 dir vs NGC5053_chi2_2dKS.csv).
import os, re, numpy as np, pandas as pd
C='/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/NGC5053/'
var=pd.read_csv('/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_work/zvar_NGC5053.csv',usecols=['mc_num','FeH'])
def post(df,s=0.003,stat='chi2',label=''):
    d=df.merge(var,on='mc_num',how='inner')
    w=np.exp(-0.5*((d[stat]-d[stat].min())/s)**2); w/=w.sum()
    out={}
    for k,c in [('age','age'),('feh','FeH'),('dm','dm'),('red','red')]:
        x=d[c].values/(1000. if k=='age' else 1.); m=(w*x).sum(); out[k]=(m,np.sqrt((w*(x-m)**2).sum()))
    print(f"{label:40s} n={len(d):7d} runs={d.mc_num.nunique():5d} best={d[stat].min():.5f} "+
          "  ".join(f"{k} {m:.3f}+-{sd:.3f}" for k,(m,sd) in out.items()), " n_eff=%.0f"%(1/(w**2).sum()))
    return d,w
ks=pd.read_csv(C+'utiles/NGC5053_chi2_2dKS.csv'); si=pd.read_csv(C+'utiles/NGC5053_chi2_simple_iso.csv')
print('published Table 7: 13.14+-0.54, -2.31+-0.11, 16.25+-0.04, 0.01+-0.01')
for s in (0.002,0.003,0.004): post(ks,s,label=f'2dKS csv s={s}')
for s in (0.002,0.003,0.004): post(si,s,label=f'simple_iso csv s={s}')
# completeness: outchi2 files not in the csv
names=os.listdir(C+'outchi2'); print('outchi2 files',len(names),' csv rows',len(ks))
keys=set(zip(ks.age.astype(int),ks.mc_num.astype(int)))
miss=[]; pat=re.compile(r'chi2_a(\d+)_mc(\d+)$')
for n in names:
    m=pat.match(n)
    if m and (int(m.group(1)),int(m.group(2))) not in keys: miss.append(n)
print('files not in csv',len(miss))
rows=[];bad=0
for n in miss:
    try:
        L=open(C+'outchi2/'+n).read().split()
        m=pat.match(n); rows.append([int(L[0]),float(L[1]),float(L[2]),float(L[3]),int(m.group(2))])
    except Exception: bad+=1
print('missing files readable',len(rows),'unreadable/empty',bad)
if rows:
    ex=pd.DataFrame(rows,columns=['age','dm','red','chi2','mc_num'])
    print('extra cells: min KS %.5f, n with KS<0.0149+0.006: %d'%(ex.chi2.min(),(ex.chi2<0.0209).sum()))
    full=pd.concat([ks,ex]).drop_duplicates(['age','mc_num'])
    post(full,0.003,label='2dKS ALL outchi2 files s=0.003')
# duplicates / failed sentinel cells in the csv
print('csv dup (age,mc):',ks.duplicated(['age','mc_num']).sum(),' KS>1 sentinel rows:',(ks.chi2>1).sum())
