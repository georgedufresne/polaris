"""W v1.4 training domain from Catherine/run/DSEE_labels.h5 (the label table of the DSEE training tracks)."""
import h5py, numpy as np
C='/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/run/DSEE_labels.h5'
with h5py.File(C,'r') as f:
    cols=[c.decode() if isinstance(c,bytes) else str(c) for c in f['columns'][:]]
    d=f['data'][:]
print(len(d),'rows; columns:',cols)
np.save('labels_small.npy', d[:, [cols.index(c) for c in ['FeH','He Abundance','AlphaFe','Mixing Length','mass','Surface Boundary Condition','mc_num']]])
for i,c in enumerate(cols):
    x=d[:,i]; q=np.percentile(x,[0,0.5,5,50,95,99.5,100])
    u=np.unique(x)
    s=f"{c:28s} min {q[0]:.4g} p0.5 {q[1]:.4g} p5 {q[2]:.4g} med {q[3]:.4g} p95 {q[4]:.4g} p99.5 {q[5]:.4g} max {q[6]:.4g} mean {x.mean():.4g} sd {x.std():.4g} nuniq {len(u)}"
    if len(u)<=12: s+='  values '+str({float(v):int((x==v).sum()) for v in u})
    print(s)
