"""F23 verify: seed-0 reproduction vs production KS, and paired-seed (CRN) gap changes old-minus-young vs binary fraction."""
import pandas as pd, numpy as np, itertools
A='/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/'
B='/dartfs-hpc/scratch/f007058/scmd_tb/'
fits={'ngc4147':(B+'ying8_W14v7/fits/NGC4147_refined',0.029),'ngc5053':(B+'ying8_W14v7/fits/NGC5053_refined',0.073),
 'm55':(B+'ying8_W14v7/fits/M55_refined',0.04),'m30':(B+'ying8_W14v7/fits/M30_refined',0.012),
 'm15_d4':(B+'m15_final_mc_refined',0.017),'m15_d4_b':(B+'m15_final_mc_refined',0.017),'tuc_d4':(B+'tuc_final_mc_refined',0.009)}
for key,(fd,f0) in fits.items():
    d=pd.read_csv(A+f'A1_impact_{key}.csv')
    c=pd.read_csv(fd+'/combined_2d_ks_results.csv',usecols=['ks_statistic','simulation_id','age_gyr','distance_modulus','extinction_ebv'])
    print('=====',key,'production f',f0)
    for (run,age,mu,e),g in d.groupby(['run','age','mu','evi']):
        s0=g[(g.seed==0)&(np.isclose(g.fbin,f0))].ks
        m=c[(c.simulation_id==run)&np.isclose(c.age_gyr,age)&np.isclose(c.distance_modulus,mu)&np.isclose(c.extinction_ebv,e)].ks_statistic
        print(f'  cell {run} {age} {mu} {e}: seed0@f0 {s0.values} production {m.values}')
    cells=sorted(d.groupby(['run','age']).groups.keys(),key=lambda x:x[1])
    fb=sorted(d.fbin.unique())
    p=d.pivot_table(index=['fbin','seed'],columns='run',values='ks')
    for (ry,ay),(ro,ao) in itertools.combinations(cells,2):
        if ao-ay<1.5: continue
        gap=(p[ry]-p[ro])  # >0 => old better
        g0=gap.loc[0.0]
        out=[]
        for f in fb:
            gf=gap.loc[f]; dd=(gf-g0).dropna()
            out.append(f'f={f}: gap {gf.mean():+.4f}  dgap {dd.mean():+.4f}+-{dd.std()/np.sqrt(len(dd)):.4f}')
        print(f'  young {ay}({ry}) vs old {ao}({ro}) [gap=KS_young-KS_old, +: old preferred]'); print('    '+'\n    '.join(out))
