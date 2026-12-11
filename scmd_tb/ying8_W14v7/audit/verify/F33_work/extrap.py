import pandas as pd, numpy as np
from scipy.optimize import minimize
class R: pass
def OLS(y,X):
    p,*_=np.linalg.lstsq(X,y,rcond=None); r=R(); r.params=p; r.rsquared=1-np.var(y-X@p)/np.var(y); return r
def GLM(n,X):
    n=np.asarray(n,float)
    fun=lambda c: np.sum(np.exp(X@c))-n@(X@c)
    jac=lambda c: X.T@np.exp(X@c)-X.T@n
    c0=np.zeros(X.shape[1]); c0[0]=np.log(n.mean()+1)
    r=R(); r.params=minimize(fun,c0,jac=jac,method='BFGS').x; return r
for d in ['analysis_noco','analysis_W14','analysis_W14feh']:
    f=pd.read_csv(f'/dartfs-hpc/scratch/f007058/{d}/filtered_ks_scmd.csv'); f['e']=f.extinction_ebv.round(2); f['dm']=f.distance_modulus.round(2)
    print('==',d,'unweighted mean age',round(f.age_gyr.mean(),3),'sd',round(f.age_gyr.std(),3))
    # best cell per sim
    b=f.loc[f.groupby('simulation_id').ks_statistic.idxmin()]
    print(' best-cell per sim: frac E0.20',round((b.e==0.2).mean(),3),'frac DM13.23',round((b.dm==13.23).mean(),3),'either',round(((b.e==0.2)|(b.dm==13.23)).mean(),3))
    # age linear model
    X=np.c_[np.ones(len(f)),f.dm-13.28,f.e-0.2]; am=OLS(f.age_gyr.values,X)
    print(' age = %.3f %+.2f*(dm-13.28) %+.2f*(E-0.2)  R2=%.2f'%(*am.params,am.rsquared))
    # Poisson quadratic fit of cell counts on grid
    dms=np.round(np.arange(13.23,13.505,0.01),2); es=np.round(np.arange(0.10,0.205,0.01),2)
    G=pd.DataFrame([(a,c) for a in dms for c in es],columns=['dm','e'])
    cnt=f.groupby(['dm','e']).size().rename('n').reset_index()
    G=G.merge(cnt,how='left').fillna(0)
    def des(g):
        x=(g.dm-13.28)/0.1; y=(g.e-0.2)/0.1
        return np.c_[np.ones(len(g)),x,y,x*x,y*y,x*y]
    pm=GLM(G.n,des(G))
    c=pm.params; H=np.array([[2*c[3],c[5]],[c[5],2*c[4]]])
    print(' poisson quad coefs',np.round(c,2),'Hessian eig',np.round(np.linalg.eigvalsh(H),2))
    if np.all(np.linalg.eigvalsh(H)<0):
        pk=np.linalg.solve(H,-c[1:3]); print(' peak at dm=%.3f E=%.3f'%(13.28+0.1*pk[0],0.2+0.1*pk[1]))
    for lo,hi,elo,ehi in [(13.23,13.50,0.10,0.20),(13.10,13.50,0.10,0.30),(13.00,13.60,0.10,0.30),(13.23,13.50,0.10,0.30),(13.10,13.50,0.10,0.20)]:
        E=pd.DataFrame([(a,cc) for a in np.arange(lo,hi+1e-6,0.01) for cc in np.arange(elo,ehi+1e-6,0.01)],columns=['dm','e'])
        w=np.exp(des(E)@c); age=am.params[0]+am.params[1]*(E.dm-13.28)+am.params[2]*(E.e-0.2)
        m=np.average(age,weights=w)
        print('  box DM %.2f-%.2f E %.2f-%.2f: mass x%.2f vs grid, model mean age %.2f, mean DM %.3f, mean E %.3f'%(lo,hi,elo,ehi,w.sum()/np.exp(des(G)@c).sum(),m,np.average(E.dm,weights=w),np.average(E.e,weights=w)))
