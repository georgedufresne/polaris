"""Stratified random sample of 47 Tuc D17-box (run, age) best cells for rescoring with the PSF table.
band 10 (ages 9.5-10.5): KS<=0.0150; bands 11-14: KS<=0.0135. Writes sample.csv with sampling fraction."""
import numpy as np, pandas as pd
c = pd.read_csv('/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_mc_refined/combined_2d_ks_results.csv',
                usecols=['ks_statistic', 'simulation_id', 'age_gyr', 'distance_modulus', 'extinction_ebv'])
c = c[(c.distance_modulus >= 13.15 - 1e-6) & (c.distance_modulus <= 13.45 + 1e-6) & (c.extinction_ebv <= 0.05 + 1e-6)]
c = c.loc[c.groupby(['simulation_id', 'age_gyr']).ks_statistic.idxmin()]
c['band'] = np.floor(c.age_gyr + 0.5 - 1e-9)   # 9.5..10.4 -> 10 etc. (half-up)
rs = np.random.RandomState(13)
out = []
for b, lim, n in ((10, 0.0150, 45), (11, 0.0135, 50), (12, 0.0135, 50), (13, 0.0135, 50), (14, 0.0135, 25)):
    pool = c[(c.band == b) & (c.ks_statistic <= lim)]
    k = min(n, len(pool))
    s = pool.iloc[rs.choice(len(pool), k, replace=False)].copy()
    s['frac'] = k / len(pool); s['pool'] = len(pool)
    out.append(s); print(b, lim, len(pool), k)
s = pd.concat(out).sample(frac=1, random_state=1)
s.to_csv('sample.csv', index=False)
for j in range(4):
    s.iloc[j::4].to_csv(f'sample_{j}.csv', index=False)
