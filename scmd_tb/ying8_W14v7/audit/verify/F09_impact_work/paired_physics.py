"""F09 impact: per-MC-set New (physics on) minus OG (physics off) age on the NGC 6791 DSEP 8.3 Gyr mock.
Same weighting as scmd_6way_compare.py (best cell per set/age, null-KDE weight, KS<=0.0468 rows already in filtered files).
Regress per-set age difference on the MC inputs that are live only in New."""
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde, spearmanr
S = '/dartfs-hpc/scratch/f007058'
IV = pd.read_csv(f'{S}/analysis_W/initial_vars.csv').rename(columns={'file_id': 'simulation_id'}).set_index('simulation_id')
boot = pd.read_csv(f'{S}/scmd_W14feh_pipeline/inputs/bootstrap_2d_ks_results.csv')
kde = gaussian_kde(boot.ks_statistic.values, bw_method='scott')
def load(p, keep=None):
    d = pd.read_csv(p)
    if keep is not None: d = d[d.simulation_id.isin(keep)]
    d['w'] = kde(d.ks_statistic.values)
    return d.loc[d.groupby(['simulation_id', 'age_gyr'])['ks_statistic'].idxmin()]
K05 = set(IV.index[IV.KTTAU.isin([0, 5])])
OG = load(f'{S}/scmd_W14feh_pipeline/inputs/filtered_ks_scmd_OG.csv')
NEW = load(f'{S}/analysis_noco/filtered_ks_scmd.csv')
def perset(d):
    g = d.groupby('simulation_id')
    return pd.DataFrame({'age': g.apply(lambda x: np.average(x.age_gyr, weights=x.w)), 'W': g.w.sum()})
po, pn = perset(OG), perset(NEW)
c = po.join(pn, lsuffix='_og', rsuffix='_new', how='inner').join(IV)
c['d'] = c.age_new - c.age_og
print('sets: OG', len(po), 'New', len(pn), 'common', len(c), ' (KTTAU 0/5 common:', c.index.isin(K05).sum(), ')')
print(f'per-set New-OG: mean {c.d.mean():+.3f} median {c.d.median():+.3f} sd {c.d.std():.3f}')
for k in [0, 1, 5]:
    s = c[c.KTTAU == k]
    if len(s): print(f'  var-file KTTAU={k}: n={len(s)} mean d {s.d.mean():+.3f} +- {s.d.std()/np.sqrt(len(s)):.3f}')
cols = ['FGRY', 'FGRZ', 'ALPHAC', 'ALPHAE', 'SSTANDARD(1) -- PP', 'SSTANDARD(6) -- P+N14', 'alexcoef', 'opalcoef2', 'talphacoef', 'plascoef', 'cocoef', 'CMIXLA', 'FeH', 'He Abundance']
print('\nSpearman rho of per-set (New-OG) and of New age / OG age with each MC input (all common sets):')
for col in cols:
    r1 = spearmanr(c[col], c.d); r2 = spearmanr(c[col], c.age_new); r3 = spearmanr(c[col], c.age_og)
    print(f'  {col:<24} d: {r1.statistic:+.3f} (p {r1.pvalue:.1e})  New: {r2.statistic:+.3f} (p {r2.pvalue:.1e})  OG: {r3.statistic:+.3f} (p {r3.pvalue:.1e})')
# linear model of d on live-only inputs
X = c[['FGRY', 'ALPHAC', 'ALPHAE', 'SSTANDARD(6) -- P+N14', 'opalcoef2', 'cocoef']].copy(); X['K0'] = (c.KTTAU == 0).astype(float); X['K1'] = (c.KTTAU == 1).astype(float)
A = np.column_stack([np.ones(len(X)), X.values]); b, *_ = np.linalg.lstsq(A, c.d.values, rcond=None)
res = c.d.values - A @ b; cov = np.linalg.inv(A.T @ A) * res.var(ddof=A.shape[1])
print('\nOLS d ~ inputs:'); [print(f'  {n:<24} {bb:+.3f} +- {np.sqrt(cv):.3f}') for n, bb, cv in zip(['const'] + list(X.columns), b, np.diag(cov))]
print(f'  R^2 = {1 - res.var()/c.d.var():.3f}')
# spread: posterior-level sd of age from all rows (paper-style pooled), and between-set sd
for name, d in [('OG', OG), ('New', NEW)]:
    dd = d[d.simulation_id.isin(c.index)]
    m = np.average(dd.age_gyr, weights=dd.w); sd = np.sqrt(np.average((dd.age_gyr - m) ** 2, weights=dd.w))
    print(f'{name} pooled (common sets): {m:.3f} +- {sd:.3f}; between-set sd of per-set means {c["age_"+name.lower()].std():.3f}')
c.to_csv('/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/verify/F09_impact_work/paired_sets.csv')
