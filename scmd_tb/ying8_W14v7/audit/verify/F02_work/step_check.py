"""F02 verify: cocoef step in Ying's Zenodo isochrones (his own var group in the same HDF5).
Features at a fixed age on his F606W/F814W isochrone; OLS on all MC inputs + step(cocoef>=c0); threshold scan.
usage: step_check.py CLUSTER AGE_MYR NRUNS"""
import sys, numpy as np, h5py
cl, agek, nr = sys.argv[1], sys.argv[2], int(sys.argv[3])
p = {"M15": "/dartfs-hpc/scratch/f007058/M15/zenodo_ying2025/M15_MC_iso.h5"}.get(cl, f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/{cl}/{cl}_MC_iso.h5")
h = h5py.File(p, "r"); keys = sorted(h.keys(), key=int)
rng = np.random.default_rng(1); sel = rng.choice(len(keys), min(nr, len(keys)), replace=False)
def feats(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    ito = int(np.argmin(np.where(v < np.max(v) - 0.5, c, np.inf)))
    ms = np.arange(ito); post = np.arange(ito, len(v))
    j2 = ms[np.argmin(abs(v[ms] - (v[ito] + 2)))]; j3 = ms[np.argmin(abs(v[ms] - (v[ito] + 3)))]
    isg = post[np.argmax(c[post] >= c[ito] + 0.10)]
    return [c[ito], v[ito], c[j2], c[j3], v[isg]]
X, Y = [], []
for i in sel:
    g = h[keys[i]]
    names = [x.decode() for x in g["var"]["block0_items"][:]]; var = g["var"]["block0_values"][0]
    cg = g["isochrones"]["cmd"]
    if agek not in cg: continue
    it = [x.decode() for x in cg[agek]["block0_items"][:]]; a = cg[agek]["block0_values"][:]
    try: f = feats(a[:, it.index("Mass")], a[:, it.index("F606W")], a[:, it.index("F814W")])  # HDF5 "F814W" column is F606W-F814W colour (convert_ying_iso.py:44)
    except Exception: continue
    X.append(var); Y.append(f)
X = np.array(X); Y = np.array(Y); fn = ["TO_c", "TO_v", "MS2_c", "MS3_c", "SGB_v"]
co = X[:, names.index("cocoef")]
use = [n for n in names if np.std(X[:, names.index(n)]) > 0]
Z = np.column_stack([X[:, names.index(n)] for n in use])
Zs = (Z - Z.mean(0)) / Z.std(0)
print(f"{cl} age {agek} Myr, {len(X)} sets; cocoef>=1 fraction {np.mean(co>=1):.3f}")
for k, n in enumerate(fn):
    y = Y[:, k]
    # threshold scan: residual SS of OLS(all inputs + step at c0)
    best = None
    for c0 in np.arange(0.80, 1.201, 0.01):
        A = np.column_stack([np.ones(len(y)), Zs, (co >= c0).astype(float)])
        b, res, *_ = np.linalg.lstsq(A, y, rcond=None); ss = np.sum((y - A @ b) ** 2)
        if best is None or ss < best[0]: best = (ss, c0, b[-1])
    A = np.column_stack([np.ones(len(y)), Zs, (co >= 1).astype(float)])
    b, *_ = np.linalg.lstsq(A, y, rcond=None); r = y - A @ b; sd = r.std()
    top = sorted(zip(use, b[1:-1]), key=lambda t: -abs(t[1]))[:4]
    # slope of cocoef within each side (per sd of full cocoef prior, 0.20)
    s_lo = np.polyfit(co[co < 1], r[co < 1] + b[1 + use.index('cocoef')] * Zs[co < 1, use.index('cocoef')], 1)[0] * 0.2
    s_hi = np.polyfit(co[co >= 1], r[co >= 1] + b[1 + use.index('cocoef')] * Zs[co >= 1, use.index('cocoef')], 1)[0] * 0.2
    print(f" {n}: step(cocoef>=1) {1000*b[-1]:+.1f} mmag, resid sd {1000*sd:.1f}; best threshold {best[1]:.2f} (step {1000*best[2]:+.1f});"
          f" within-side cocoef slope per 0.2: <1 {1000*s_lo:+.1f}, >=1 {1000*s_hi:+.1f}; top inputs (mmag/sd): "
          + ", ".join(f"{u} {1000*v:+.1f}" for u, v in top) + f"; alexcoef {1000*b[1+use.index('alexcoef')]:+.1f}")
