import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
S='/dartfs-hpc/scratch/f007058'
IV=pd.read_csv(f'{S}/analysis_W/initial_vars.csv').rename(columns={'file_id':'simulation_id'}).set_index('simulation_id')
print('FGRY range in var files: min %.3f p5 %.3f median %.3f p95 %.3f max %.3f'%tuple(np.percentile(IV.FGRY,[0,5,50,95,100])))
kde=gaussian_kde(pd.read_csv(f'{S}/scmd_W14feh_pipeline/inputs/bootstrap_2d_ks_results.csv').ks_statistic.values,bw_method='scott')
def load(p):
    d=pd.read_csv(p); d['w']=kde(d.ks_statistic.values)
    return d.loc[d.groupby(['simulation_id','age_gyr'])['ks_statistic'].idxmin()]
O=load(f'{S}/scmd_W14feh_pipeline/inputs/filtered_ks_scmd_OG.csv'); N=load(f'{S}/analysis_noco/filtered_ks_scmd.csv')
com=np.intersect1d(O.simulation_id.unique(),N.simulation_id.unique())
O=O[O.simulation_id.isin(com)]; N=N[N.simulation_id.isin(com)]
go=O.groupby('simulation_id').indices; gn=N.groupby('simulation_id').indices
def st(d,idx):
    a=d.age_gyr.values[idx]; w=d.w.values[idx]; m=np.average(a,weights=w); return m,np.sqrt(np.average((a-m)**2,weights=w))
rng=np.random.default_rng(1); out=[]
for i in range(1000):
    pk=rng.choice(com,len(com))
    io=np.concatenate([go[s] for s in pk]); inn=np.concatenate([gn[s] for s in pk])
    mo,so=st(O,io); mn,sn=st(N,inn); out.append((mn-mo,sn-so))
out=np.array(out); m0=st(O,np.arange(len(O))); m1=st(N,np.arange(len(N)))
print(f'n common {len(com)}; OG {m0[0]:.3f}+-{m0[1]:.3f}  New {m1[0]:.3f}+-{m1[1]:.3f}')
print(f'mean diff {m1[0]-m0[0]:+.3f} +- {out[:,0].std():.3f};  sd diff {m1[1]-m0[1]:+.3f} +- {out[:,1].std():.3f}; 95% CI sd diff {np.percentile(out[:,1],[2.5,97.5])}')
ex=m1[1]**2-m0[1]**2; print(f'implied extra quadrature spread {np.sign(ex)*np.sqrt(abs(ex)):.3f} Gyr')
