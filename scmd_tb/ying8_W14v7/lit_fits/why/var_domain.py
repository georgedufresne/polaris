"""Are the M30/M55/M55A/M15 W var sets inside W's training domain? (marginals + Y-vs-[Fe/H] joint)."""
import glob, numpy as np, h5py
C='/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/run/DSEE_labels.h5'
with h5py.File(C,'r') as f:
    cols=[c.decode() if isinstance(c,bytes) else str(c) for c in f['columns'][:]]
    d=f['data'][:]
T={c:d[:,i] for i,c in enumerate(cols)}
# var-file order (22 lines) -> training column
names=['FeH','He Abundance','AlphaFe','Mixing Length','He Diffusion','Heavy Element Diffusion','Surface Boundary Condition',
 'Envelope Overshooting','Core Overshooting','PP','He3+He3','He3+He4','P+C12','P+C13','P+N14','P+O16','Low Temp Opacity',
 'High Temp Opacity','Triple-Alpha','Plasma Neutrino Loss','Conductive Opacity','C12+He4']
used={'FeH','He Abundance','AlphaFe','Mixing Length','He Diffusion','Heavy Element Diffusion','Surface Boundary Condition','PP','He3+He3','He3+He4','P+N14','P+O16','Low Temp Opacity','Triple-Alpha','Plasma Neutrino Loss','Conductive Opacity'}
G='/dartfs-hpc/scratch/f007058/emul_W14/gc_v7'
# Y relation in training
feh=T['FeH']; Y=T['He Abundance']
for lo,hi in [(-2.5,-2.1),(-2.1,-1.7),(-1.3,-0.9)]:
    m=(feh>lo)&(feh<hi)
    print(f"training [Fe/H] {lo}..{hi}: n={m.sum()}, Y min {Y[m].min():.4f} p1 {np.percentile(Y[m],1):.4f} med {np.median(Y[m]):.4f} p99 {np.percentile(Y[m],99):.4f} max {Y[m].max():.4f}; Y - y_prim range {np.min(Y[m]-T['y_prim'][m]):.4f}..{np.max(Y[m]-T['y_prim'][m]):.4f}")
for key in ['m30','m55','m55a','m15','ngc4147','ngc5466']:
    fs=sorted(glob.glob(f'{G}/{key}_1000/var/varfeh*'))
    if not fs: print(key,'no var'); continue
    V=np.array([[float(l.split()[0]) for l in open(f) if l.strip()][:22] for f in fs])
    print(f"\n== {key}: {len(V)} var sets ({fs[0].split('/')[-1]} ...)")
    for j,nm in enumerate(names):
        x=V[:,j]; t=T[nm]
        if nm=='Conductive Opacity':
            note='(W run at 0: cond=zero)'
        else: note=''
        lo,hi=t.min(),t.max()
        nout=((x<lo-1e-6)|(x>hi+1e-6)).sum()
        flag='' if nm in used else ' [dropped by W]'
        extra=''
        if nm=='AlphaFe': extra=' values '+str({round(float(v),2):int((x==v).sum()) for v in np.unique(x)})
        print(f"  {nm:26s} sets {x.min():.4f}..{x.max():.4f} (mean {x.mean():.4f} sd {x.std():.4f}); train {lo:.4f}..{hi:.4f}; outside {nout}{flag} {note}{extra}")
    # joint Y vs FeH: training Y range at each set's [Fe/H] +-0.05 (note W gets converted [Fe/H] ~ -0.05)
    yo=0
    ymin_at=[];ymax_at=[]
    for fe,yy in zip(V[:,0],V[:,1]):
        m=np.abs(feh-(fe-0.05))<0.05
        a,b=Y[m].min(),Y[m].max(); ymin_at.append(a); ymax_at.append(b)
        if yy<a-1e-5 or yy>b+1e-5: yo+=1
    print(f"  JOINT: Y outside the training Y range at its [Fe/H] (+-0.05): {yo}/{len(V)}; training Y at these [Fe/H]: {np.min(ymin_at):.4f}..{np.max(ymax_at):.4f}")
