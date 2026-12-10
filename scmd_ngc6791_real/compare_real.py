#!/usr/bin/env python3
"""NGC 6791 real-data comparison (2026-12-10): OG (the paper's 2025-12-30 real-data run) vs DSEP3 physics on ("New",
Isochrones_noco) vs W v1.4 with [Fe/H] for our Z ("W14feh"), all fitted to the real Gaia sample
(inputs/cleaned_ngc6791_no_blue_stragglers.csv, 1182 stars in 16.25 < G < 18).
Same method as ../scmd_W14feh_pipeline/scmd_6way_compare.py: KTTAU 0/5 sets only; rows with KS <= 0.0468 (3 sigma of the
paper's bootstrap null, mean 0.0268, sd 0.0067); weight = that null's KDE at each KS; one best DM/E per (set, age);
age = weighted mean of the 0.1 Gyr histogram; paired bootstrap over common sets for differences.
Legs fitted here with identical code: OG (the 661 sets common to New and W14feh), New, W14feh. The main comparisons
are between those. "OG paper" (the paper's run, older code) checks the code: OG - OG paper on common sets. The earlier
fits of the DSEP 8.3 Gyr mock (OG/New/W14feh mock) show the real-minus-mock shift.
    compare_real.py   -> comparison_real.txt (this folder)"""
import os

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

S = '/dartfs-hpc/scratch/f007058'
H = '/dartfs-hpc/rc/home/8/f007058'
X = f'{S}/scmd_ngc6791_real'
KS_CUT = 0.0468
OUT = f'{X}/comparison_real.txt'
N_BOOT = 2000
RNG = np.random.default_rng(20261210)
COLS = ['ks_statistic', 'simulation_id', 'age_gyr', 'distance_modulus', 'extinction_ebv']

IV = pd.read_csv(f'{S}/analysis_W/initial_vars.csv').rename(columns={'file_id': 'simulation_id'}).set_index('simulation_id')
KEEP = set(IV.index[IV.KTTAU.isin([0, 5])])
boot = pd.read_csv(f'{X}/inputs/bootstrap_2d_ks_results.csv')
kde = gaussian_kde(boot.ks_statistic.values, bw_method='scott')
age_bins = np.arange(3.95, 12.15, 0.1)
age_ctr = (age_bins[:-1] + age_bins[1:]) / 2


def og_paper_filtered():
    """KS <= cut rows of the paper's real-data run (cached in OG_paper/filtered_ks_scmd.csv)."""
    f = f'{X}/OG_paper/filtered_ks_scmd.csv'
    if not os.path.exists(f):
        os.makedirs(os.path.dirname(f), exist_ok=True)
        parts = []
        for ch in pd.read_csv(f'{H}/combined_2d_ks_results_20251230_000335.csv', usecols=COLS + ['n_observed'],
                              chunksize=1_000_000):
            assert (ch.n_observed == 1182).all()
            parts.append(ch.loc[ch.ks_statistic <= KS_CUT, COLS])
        pd.concat(parts).to_csv(f, index=False)
    return f


LEGS = {  # name: (filtered table, combined table for "fitted" counts or None)
    'OG paper': (og_paper_filtered(), f'{H}/combined_2d_ks_results_20251230_000335.csv'),
    'New': (f'{X}/noco/analysis/filtered_ks_scmd.csv', None),
    'W14feh': (f'{X}/W14feh/analysis/filtered_ks_scmd.csv', None),
    'OG': (f'{X}/OG/analysis/filtered_ks_scmd.csv', None),
    'OG mock': (f'{S}/scmd_W14feh_pipeline/inputs/filtered_ks_scmd_OG.csv', None),
    'New mock': (f'{S}/analysis_noco/filtered_ks_scmd.csv', None),
    'W14feh mock': (f'{S}/analysis_W14feh/filtered_ks_scmd.csv', None),
}


def load(p):
    d = pd.read_csv(p, usecols=COLS)
    d = d[d.simulation_id.isin(KEEP) & (d.ks_statistic <= KS_CUT)]
    d['w'] = kde(d.ks_statistic.values)
    return d.loc[d.groupby(['simulation_id', 'age_gyr'])['ks_statistic'].idxmin()].reset_index(drop=True)


def wmean(v, w):
    h, _ = np.histogram(v, bins=age_bins, weights=w)
    return float(np.sum(age_ctr * h / h.sum())) if h.sum() > 0 else np.nan


def fitted(leg):
    p = LEGS[leg][0].replace('filtered_ks_scmd.csv', '')
    c = LEGS[leg][1]
    if c is None:
        cands = sorted([f for f in os.listdir(p) if f.startswith('combined_2d_ks_results_')]) if os.path.isdir(p) else []
        c = f'{p}{cands[-1]}' if cands else None
    if c is None:
        return np.nan
    ids = pd.read_csv(c, usecols=['simulation_id']).simulation_id.unique()
    return len(set(ids) & KEEP)


D = {k: load(v[0]) for k, v in LEGS.items() if os.path.exists(v[0])}
L = []
A = L.append
A('=' * 112)
A('NGC 6791, REAL Gaia data (1182 stars): OG (paper run 2025-12-30) | New (DSEP3 physics on) | W14feh (W v1.4, [Fe/H] for our Z)')
A('=' * 112)
A('Same pipeline settings, KS cut 0.0468 (3 sigma of the paper bootstrap null), KTTAU 0/5 sets only. "mock" legs = the')
A('earlier fits of the DSEP 8.3 Gyr mock; OG = the paper's OG isochrones refitted here with the same code as New and W14feh.')
A('')
A(f'{"leg":<13}{"rows kept":>11}{"MC sets":>9}{"best KS":>9}{"sets kept/fitted":>20}')
for k, d in D.items():
    nf = fitted(k)
    fr = f'{d.simulation_id.nunique()}/{nf}' if nf == nf else '-'
    A(f'{k:<13}{len(d):>11,}{d.simulation_id.nunique():>9,}{d.ks_statistic.min():>9.4f}{fr:>20}')
A('')
A('-' * 112)
A('PARAMETER POSTERIORS (null-KDE weighted mean +/- sd)')
A('-' * 112)
A(f'{"Parameter":<15}' + ''.join(f'{k:>16}' for k in D))
for lab, col, f in [('Age (Gyr)', 'age_gyr', 3), ('[Fe/H]', 'FeH', 3), ('Dist. Mod.', 'distance_modulus', 3),
                    ('E(B-V)', 'extinction_ebv', 3), ('He (Y)', 'He Abundance', 4), ('[alpha/Fe]', 'alphafe', 3),
                    ('Mixing Length', 'CMIXLA', 3)]:
    row = f'{lab:<15}'
    for k, d in D.items():
        x = d[col].values if col in d else IV.loc[d.simulation_id, col].values
        m = np.average(x, weights=d.w)
        row += f'{f"{m:.{f}f}+/-{np.sqrt(np.average((x - m) ** 2, weights=d.w)):.{f}f}":>16}'
    A(row)
A(f'{"Age (hist)":<15}' + ''.join(f'{wmean(d.age_gyr.values, d.w.values):>16.3f}' for d in D.values()))
A('')
A('-' * 112)
A('AGE: paired difference on the MC sets common to each pair (bootstrap over sets)')
A('-' * 112)
A(f'{"comparison":<26}{"delta age":>11}{"SE":>8}{"z":>8}{"95% CI":>22}')
pairs = [('New', 'OG'), ('W14feh', 'OG'), ('W14feh', 'New'), ('OG', 'OG paper'), ('New', 'OG paper'),
         ('W14feh', 'OG paper'), ('OG paper', 'OG mock'), ('OG', 'OG mock'), ('New', 'New mock'), ('W14feh', 'W14feh mock')]
for a, b in pairs:
    if a not in D or b not in D:
        continue
    da, db = D[a], D[b]
    common = np.intersect1d(da.simulation_id.unique(), db.simulation_id.unique())
    if len(common) < 2:
        continue
    ca, cb = da[da.simulation_id.isin(common)], db[db.simulation_id.isin(common)]
    ga, gb = ca.groupby('simulation_id').indices, cb.groupby('simulation_id').indices
    va, wa, vb, wb = ca.age_gyr.values, ca.w.values, cb.age_gyr.values, cb.w.values
    obs = wmean(va, wa) - wmean(vb, wb)
    sets = np.asarray(sorted(common))
    diffs = np.empty(N_BOOT)
    for i in range(N_BOOT):
        pick = RNG.integers(0, len(sets), len(sets))
        ia = np.concatenate([ga[sets[j]] for j in pick])
        ib = np.concatenate([gb[sets[j]] for j in pick])
        diffs[i] = wmean(va[ia], wa[ia]) - wmean(vb[ib], wb[ib])
    se = diffs.std(ddof=1)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    A(f'{f"{a} - {b}":<26}{obs:>+11.4f}{se:>8.4f}{obs / se:>8.2f}{f"[{lo:+.4f}, {hi:+.4f}]":>22}   n={len(common)}')
if 'OG' in D and 'OG paper' in D:
    A('')
    A('-' * 112)
    A('CODE CHECK: OG refit with the current code vs the paper run (same OG isochrones, same real data), per set')
    A('-' * 112)
    og, pp = D['OG'], D['OG paper']
    rows = []
    for s_ in sorted(set(og.simulation_id) | set(pp.simulation_id)):
        a, b = og[og.simulation_id == s_], pp[pp.simulation_id == s_]
        if s_ not in set(int(x) for x in open(f'{X}/OG_runs.txt').read().split()):
            continue
        rows.append((s_, len(a) > 0, len(b) > 0, wmean(a.age_gyr.values, a.w.values) if len(a) else np.nan,
                     wmean(b.age_gyr.values, b.w.values) if len(b) else np.nan))
    r = pd.DataFrame(rows, columns=['set', 'kept_now', 'kept_paper', 'age_now', 'age_paper'])
    A(f'sets kept (KS <= cut): now {int(r.kept_now.sum())}, paper {int(r.kept_paper.sum())}, both {int((r.kept_now & r.kept_paper).sum())}, '
      f'of {len(set(int(x) for x in open(f"{X}/OG_runs.txt").read().split()))} sets refitted')
    b = r[r.kept_now & r.kept_paper]
    if len(b):
        dd = b.age_now - b.age_paper
        A(f'per-set age (now - paper) on sets kept by both: mean {dd.mean():+.3f}, median {dd.median():+.3f}, sd {dd.std():.3f}, n {len(b)}'
          f'  (sCMD Monte Carlo noise alone ~0.05-0.07 Gyr per set)')
    for nm, d in (('now', og), ('paper', pp)):
        bk = d[d.simulation_id.isin(r.set)].groupby('simulation_id').ks_statistic.min()
        A(f'best KS per kept set, {nm:<5}: median {bk.median():.4f}, 16-84% {bk.quantile(.16):.4f}-{bk.quantile(.84):.4f}')
A('')
t = '\n'.join(L)
open(OUT, 'w').write(t + '\n')
print(t)
print(f'\nSaved -> {OUT}')
