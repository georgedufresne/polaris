import pandas as pd, numpy as np, json
a=pd.read_csv('age_impact.csv'); a=a[a.label=='47Tuc_DSEP4_D17']
b=pd.read_csv('age_impact_seeds.csv'); b=b[b.label=='47Tuc_DSEP4_D17']
r=pd.concat([a,b]); r=r[r.alpha.isin([-0.45,-0.84])]
cut=0.01059
bs=json.load(open('/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_mc_refined/bootstrap_summary.json')); print(bs, bs['ks_mean']+3*bs['ks_std'])
print(r.groupby('seed').size())
g=r.groupby(['age','alpha'])
t=pd.DataFrame({'mean':g.ks.mean(),'n':g.size(),'npass':g.apply(lambda x:(x.ks<=cut).sum()),'min':g.ks.min()}).unstack()
print(t.to_string(float_format=lambda v:f'{v:.4f}'))
# per-seed-set
for name,d in [('s0,7',a),('s13,21',b)]:
  d=d[d.alpha.isin([-0.45,-0.84])]
  p=d.pivot_table(index=['age','run','mu','E','seed'],columns='alpha',values='ks').reset_index()
  p['d']=p[-0.84]-p[-0.45]
  q=p.groupby('age').agg(m45=(-0.45,'mean'),m84=(-0.84,'mean'),dmean=('d','mean'),dmin=('d','min'),dmax=('d','max'),pass45=(-0.45,lambda x:(x<=cut).sum()),pass84=(-0.84,lambda x:(x<=cut).sum()),n=('d','size'))
  print(name);print(q.to_string(float_format=lambda v:f'{v:.4f}'))
  dd=p.groupby('age').d.agg(['mean','sem']); w=1/dd['sem']**2
  c=np.polyfit(dd.index,dd['mean'],1,w=1/dd['sem']); print('slope dKS/dage',c[0])
# min KS per age per alpha (2-seed-set combined, cell-mean over seeds)
cm=r.groupby(['age','alpha','run','mu','E']).ks.mean().reset_index()
print(cm.groupby(['age','alpha']).ks.min().unstack().to_string(float_format=lambda v:f'{v:.4f}'))
