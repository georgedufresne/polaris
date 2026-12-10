"""F02 verify: colour step at cocoef = 1 in Ying's own Zenodo isochrones (no W/DSEP4), other MC inputs regressed out.
usage: cocoef_step.py CLUSTER AGE NRUNS"""
import sys, numpy as np, h5py
F = "/dartfs-hpc/scratch/f007058"
H = {"M15": f"{F}/M15/zenodo_ying2025/M15_MC_iso.h5"}
for c in ("NGC4147", "NGC5053", "NGC5466", "M55", "M30"): H[c] = f"{F}/scmd_tb/ying8_W14v7/zenodo/{c}/{c}_MC_iso.h5"
cl, age, nr = sys.argv[1], sys.argv[2], int(sys.argv[3])
h = h5py.File(H[cl], "r"); keys = sorted(h.keys(), key=int)
rng = np.random.default_rng(1); keys = list(rng.choice(keys, min(nr, len(keys)), replace=False))
rows, V = [], []
for k in keys:
    g = h[k]
    try: a = g["isochrones"]["cmd"][age]["block0_values"][:]
    except KeyError: continue
    it = [x.decode() for x in g["isochrones"]["cmd"][age]["block0_items"][:]]
    m, v, c = a[:, it.index("Mass")], a[:, it.index("F606W")], a[:, it.index("F814W")]  # 'F814W' column = F606W-F814W colour
    o = np.argsort(m, kind="mergesort"); m, v, c = m[o], v[o], c[o]
    ok = np.isfinite(v) & np.isfinite(c); v, c = v[ok], c[ok]
    if len(v) < 200: continue
    ito = int(np.argmin(np.where(v < np.max(v) - 0.5, c, np.inf)))
    ms = slice(0, ito); post = np.arange(ito, len(v))
    r = [c[ito], v[ito]]
    for d in (1, 2, 3):   # MS colour at V_TO + d (MS is monotone in v)
        vv, cc = v[ms][::-1], c[ms][::-1]
        r.append(np.interp(v[ito] + d, vv, cc) if vv.min() <= v[ito] + d <= vv.max() else np.nan)
    j = post[np.argmin(abs(v[post] - (v[ito] - 2.0)))]; r.append(c[j])        # RGB colour 2 mag above TO
    isg = post[np.argmax(c[post] >= c[ito] + 0.10)]; r.append(v[isg])         # SGB F606W
    rows.append(r)
    vv = g["var"]["block0_values"][0]; V.append(vv)
items = [x.decode() for x in h[keys[0]]["var"]["block0_items"][:]]
R, V = np.array(rows), np.array(V); co = V[:, items.index("cocoef")]
names = ["TO_c", "TO_v", "MS1_c", "MS2_c", "MS3_c", "RGB_c", "SGB_v"]
X0 = [np.ones(len(V))] + [V[:, i] for i, n in enumerate(items) if n not in ("cocoef", "KTTAU") and np.std(V[:, i]) > 0]
kt = V[:, items.index("KTTAU")]
for u in np.unique(kt)[1:]: X0.append((kt == u).astype(float))
lo = (co < 1).astype(float)
X = np.column_stack(X0 + [lo, lo * (co - 1), (1 - lo) * (co - 1)])
print(f"{cl} {age} Myr: {len(R)} runs, cocoef<1: {int(lo.sum())}, cocoef range {co.min():.3f}-{co.max():.3f}")
print("  quantity: step = (cocoef<1) - (cocoef>=1) at cocoef->1 [mmag], slope below / above [mmag per unit cocoef], raw median diff [mmag]")
for i, n in enumerate(names):
    y = R[:, i]; ok = np.isfinite(y)
    b, res, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
    e = y[ok] - X[ok] @ b; s2 = e @ e / (ok.sum() - X.shape[1]); cov = s2 * np.linalg.inv(X[ok].T @ X[ok])
    se = np.sqrt(np.diag(cov))
    raw = np.median(y[ok & (lo > 0)]) - np.median(y[ok & (lo == 0)])
    print(f"  {n:6s} step {1000*b[-3]:+6.1f} +- {1000*se[-3]:4.1f}, slope below {1000*b[-2]:+6.1f} +- {1000*se[-2]:5.1f}, above {1000*b[-1]:+6.1f} +- {1000*se[-1]:5.1f}; raw {1000*raw:+6.1f}; resid sd {1000*np.sqrt(s2):.1f}")
# binned residual (all but cocoef terms) for MS2_c to show flatness
y = R[:, 3]; ok = np.isfinite(y); Xn = np.column_stack(X0)
b, *_ = np.linalg.lstsq(Xn[ok], y[ok], rcond=None); e = y[ok] - Xn[ok] @ b; cc = co[ok]
edges = np.quantile(cc, np.linspace(0, 1, 11))
print("  MS2_c residual (other inputs removed) by cocoef decile, mmag: " + ", ".join(
    f"{0.5*(edges[i]+edges[i+1]):.2f}:{1000*np.mean(e[(cc>=edges[i])&(cc<=edges[i+1])]):+.0f}" for i in range(10)))
