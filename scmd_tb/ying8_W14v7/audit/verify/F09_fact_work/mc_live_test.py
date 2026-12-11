"""F09 check: are var-file physics live in OG (Isochrones_Only_July_10) vs New (Isochrones_noco)?
For runs 20000.., read the isochrone block nearest 8.5 Gyr; at the turnoff (max log_Teff, log_L>-0.5)
record surface_he4/Yinit (diffusion -> FGRY/FGRZ), turnoff log_Teff, and max log_L (tip).
Spearman correlations with var-file inputs (analysis_noco/initial_vars.csv)."""
import sys, numpy as np, pandas as pd, os
from scipy.stats import spearmanr
SETS = {'OG': '/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10/{r}/isos/isochrones_example.txt',
        'New': '/dartfs-hpc/scratch/f007058/Isochrones_noco/{r}/isos/isochrones_example.txt'}
TARGET = 8.5e9
iv = pd.read_csv('/dartfs-hpc/scratch/f007058/analysis_noco/initial_vars.csv')
iv['file_id'] = iv['file_id'].astype(int)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 60
runs = [r for r in iv.file_id if 20000 <= r < 30000][:N*2]

def read_block(path):
    Y = None; rows = []; got = False
    with open(path) as f:
        for i, line in enumerate(f):
            if i == 4:
                Y = float(line.split()[1]); Z = float(line.split()[2])
            if line.startswith('#') or not line.strip():
                if got: break
                continue
            p = line.split()
            age = float(p[1])
            if abs(age - TARGET) < 1e7:
                got = True; rows.append([float(x) for x in p])
            elif got:
                break
    return Y, Z, np.array(rows)

out = []
for r in runs:
    rec = {'file_id': r}
    ok = True
    for s, tpl in SETS.items():
        p = tpl.format(r=r)
        if not os.path.exists(p): ok = False; break
        Y, Z, b = read_block(p)
        if b.size == 0: ok = False; break
        logL, logT, he4 = b[:, 7], b[:, 10], b[:, 15]
        ms = logL > -0.5
        j = np.argmax(np.where(ms, logT, -9))
        rec[f'{s}_Z'] = Z
        rec[f'{s}_heTO'] = he4[j] / Y
        rec[f'{s}_logTeffTO'] = logT[j]
        rec[f'{s}_tip'] = logL.max()
    if ok: out.append(rec)
    if len(out) >= N: break
d = pd.DataFrame(out).merge(iv, on='file_id')
d.to_csv(os.path.join(os.path.dirname(__file__), f'mc_live_test_{N}.csv'), index=False)
print('n runs', len(d))
for s in SETS:
    print(f'== {s}: surface he4/Y at TO: mean {d[s+"_heTO"].mean():.4f} sd {d[s+"_heTO"].std():.4f}; tip logL {d[s+"_tip"].mean():.3f} +- {d[s+"_tip"].std():.3f}')
    for v in ['FGRY', 'FGRZ', 'KTTAU', 'CMIXLA', 'He Abundance', 'FeH', 'alexcoef', 'plascoef', 'SSTANDARD(6) -- P+N14']:
        for q in ['heTO', 'logTeffTO', 'tip']:
            rho, pv = spearmanr(d[v], d[f'{s}_{q}'])
            print(f'   {v:24s} vs {q:10s} rho {rho:+.3f} p {pv:.2g}')
# KTTAU split of TO Teff residual after CMIXLA/FeH/Y linear fit
for s in SETS:
    X = np.column_stack([np.ones(len(d)), d['CMIXLA'], d['FeH'], d['He Abundance']])
    y = d[s+'_logTeffTO'].values
    res = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    print(s, 'TO logTeff residual by KTTAU:', {k: round(float(res[d.KTTAU == k].mean()), 5) for k in sorted(d.KTTAU.unique())},
          'resid sd', round(float(res.std()), 5))
