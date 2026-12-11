"""Posterior age of 47 Tuc DSEP4 D17 strict: production (full grid) vs stratified sample with production KS vs with table KS."""
import glob, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
B = '/dartfs-hpc/scratch/f007058/scmd_tb/tuc_final_mc_refined'
boot = pd.read_csv(f'{B}/bootstrap_2d_ks_results.csv', usecols=['ks_statistic']).ks_statistic.values
cut = boot.mean() + 3 * boot.std(); kde = gaussian_kde(boot, bw_method='scott')
print(f'null {boot.mean():.5f} +- {boot.std():.5f} cut {cut:.5f} n={len(boot)}')
def post(df, ks, w=None, label=''):
    m = df[ks] <= cut
    d = kde(df.loc[m, ks].values) * (1 if w is None else df.loc[m, w].values)
    a = df.loc[m, 'age_gyr'].values
    mu = np.sum(d * a) / d.sum(); sd = np.sqrt(np.sum(d * (a - mu) ** 2) / d.sum())
    bands = pd.Series(d, index=np.floor(a + 0.5 - 1e-9)).groupby(level=0).sum() / d.sum()
    print(f'{label:40s} rows {m.sum():4d} (eff {np.sum(1 if w is None else df.loc[m, w]):.0f}) runs {df.loc[m, "simulation_id"].nunique():3d}  age {mu:.2f} +- {sd:.2f}  weight by band {bands.round(3).to_dict()}')
    return mu, sd
c = pd.read_csv(f'{B}/combined_2d_ks_results.csv', usecols=['ks_statistic', 'simulation_id', 'age_gyr', 'distance_modulus', 'extinction_ebv'])
c = c[(c.distance_modulus >= 13.15 - 1e-6) & (c.distance_modulus <= 13.45 + 1e-6) & (c.extinction_ebv <= 0.05 + 1e-6)]
c = c.loc[c.groupby(['simulation_id', 'age_gyr']).ks_statistic.idxmin()]
post(c, 'ks_statistic', label='production, full grid')
s = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('s_*.out.csv'))])
# re-derive sampling fraction from the realised sample (some processes may have stopped early)
s['band'] = np.floor(s.age_gyr + 0.5 - 1e-9)
s['iw'] = s.pool / s.groupby('band').band.transform('size')
print(s.groupby('band').agg(n=('iw', 'size'), pool=('pool', 'first')).T)
post(s, 'ks_statistic', 'iw', 'production KS, sample (IPW)')
post(s, 'ks_table', 'iw', 'table KS, sample (IPW)')
s['d'] = s.ks_table - s.ks_statistic
print(s.groupby('band').d.describe()[['count', 'mean', 'std', 'min', 'max']].round(4))
print('pass prod/table by band:', s.groupby('band').apply(lambda g: f'{(g.ks_statistic<=cut).sum()}/{(g.ks_table<=cut).sum()} of {len(g)}').to_dict())
# lowest table KS
print(s.nsmallest(8, 'ks_table')[['simulation_id', 'age_gyr', 'distance_modulus', 'extinction_ebv', 'ks_statistic', 'ks_table']])
