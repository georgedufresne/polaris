import pandas as pd, numpy as np
for d,fn in [('analysis_noco','combined_2d_ks_results_20261123_101219.csv'),('analysis_W14feh','combined_2d_ks_results_20261123_101258.csv')]:
    c=pd.read_csv(f'/dartfs-hpc/scratch/f007058/{d}/{fn}',usecols=['simulation_id','ks_statistic','age_gyr','distance_modulus','extinction_ebv'])
    c['e']=c.extinction_ebv.round(2); c['dm']=c.distance_modulus.round(2)
    b=c.loc[c.groupby('simulation_id').ks_statistic.idxmin()].copy()
    b['edge']=np.where((b.e==0.2)&(b.dm==13.23),'corner',np.where(b.e==0.2,'E0.20',np.where(b.dm==13.23,'DM13.23',np.where(b.e==0.1,'E0.10',np.where(b.dm==13.5,'DM13.50','interior')))))
    b['pass']=b.ks_statistic<=0.0468
    print('==',d,'sims',len(b),'passing',b['pass'].sum())
    print(b.groupby(['edge','pass']).agg(n=('age_gyr','size'),age=('age_gyr','mean'),ks=('ks_statistic','median')).round(3))
    # per-sim KS at edge minus KS one step inside along DM and E, for sims with best at DM edge
    out=[]
    for sid,g in c.groupby('simulation_id'):
        bb=g.loc[g.ks_statistic.idxmin()]
        if bb.dm==13.23:
            inn=g[(g.dm==13.24)&(g.e==bb.e)&(g.age_gyr==bb.age_gyr)]
            if len(inn): out.append(inn.ks_statistic.min()-bb.ks_statistic)
    out=np.array(out); print(' DM-edge best sims: KS(13.24)-KS(13.23) same age/E: n=%d median %.4f'%(len(out),np.median(out)) if len(out) else ' none')
