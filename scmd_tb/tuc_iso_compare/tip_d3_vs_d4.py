"""RGB tip of the 47 Tuc isochrones at 12 Gyr: DSEP3 (../tuc_iso, ~/dsepX_fixed) vs DSEP4 with Monte Carlo on
(../tuc_iso_d4v2_mcfix). Prints the brightest point (log L, He core mass) of each. 2026-12-06."""
import os, numpy as np
D3="/dartfs-hpc/scratch/f007058/scmd_tb/tuc_iso/{run}/isos/isochrones_example.txt"
D4="/dartfs-hpc/scratch/f007058/scmd_tb/tuc_iso_d4v2_mcfix/{run}/isos/isochrones_example.txt"
def read(p):
    out={}; hdr=None; rows=[]
    for line in open(p):
        if line.startswith('# EEP'): hdr=line[1:].split(); continue
        if line.startswith('#') or not line.strip():
            continue
        v=line.split(); 
        if hdr and len(v)==len(hdr): rows.append([float(x) for x in v])
    a=np.array(rows); c={h:i for i,h in enumerate(hdr)}
    return a,c
runs=sorted(int(r) for r in os.listdir("/dartfs-hpc/scratch/f007058/scmd_tb/tuc_iso_d4v2_mcfix") if r.isdigit())
print("run  age  | DSEP3: maxlogL  Mcore(He)  lastEEP | DSEP4: maxlogL Mcore lastEEP")
for r in runs[:20]:
    if not (os.path.isfile(D3.format(run=r)) and os.path.isfile(D4.format(run=r))): continue
    out=[]
    for P in (D3,D4):
        a,c=read(P.format(run=r))
        ages=a[:,c['isochrone_age_yr']]
        sel=np.isclose(ages,12e9,rtol=1e-3)
        b=a[sel]
        i=np.argmax(b[:,c['log_L']])
        out.append((b[i,c['log_L']],b[i,c['he_core_mass']],int(b[:,c['EEP']].max())))
    print(r,"12 |",*["%.3f %.3f %d |"%o for o in out])
