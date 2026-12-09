#!/usr/bin/env python3
"""A4 audit: per-cluster F606W share k of the colour zero-point pattern (diag_generic.py sections [4], [5]
re-done without the model part), plus the size of the applied zp map. Read-only on the fits.
  zpk.py FITDIR  (setup.json from FITDIR; code from FITDIR/code)"""
import json, sys, time
import numpy as np
from scipy.spatial import cKDTree
D = sys.argv[1]
sys.path.insert(0, f"{D}/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
t0 = time.time()
base = {k: v for k, v in json.load(open(f"{D}/setup.json")).items() if k in Setup.__dataclass_fields__}
sgb = base["sgb_v"]
to = base["ridge_exclude"][0][0][0] + 0.12          # turnoff colour as make_setups placed the BSS box
if base["name"] == "47Tuc":
    to = 0.52
ms_lo, ms_hi = base["zp_ref"]
sc_lo, sc_hi = to + 0.04, to + 0.15                 # M15 diag3: 0.53-0.64 for TO 0.488
sm_lo, sm_hi = sgb - 0.44, sgb + 0.36               # M15 diag3: 18.2-19.0 for SGB 18.64
if len(sys.argv) > 2:
    sc_lo, sc_hi, sm_lo, sm_hi, ms_lo, ms_hi = map(float, sys.argv[2].split(","))
# context without the zp map: raw colours
d = dict(base); d["zp_correct"] = False
C = context(Setup(**d))
fit = C.ast._args[0]
xc, yc = C.ast.centre_xy
v, c, x, y = fit.v.values, (fit.v - fit.i).values, fit.x.values, fit.y.values
r = np.hypot(x - xc, y - yc)
rid = C.rcut.ridge
m1 = rid.mag > ms_lo - 0.2; o1 = np.argsort(rid.mag[m1])
ms_c = lambda V: np.interp(V, rid.mag[m1][o1], rid.color[m1][o1])
m2 = (rid.mag > sm_lo) & (rid.mag < sm_hi) & (rid.color > sc_lo - 0.02) & (rid.color < sc_hi + 0.02)
o2 = np.argsort(rid.color[m2])
sgb_v = lambda col: np.interp(col, rid.color[m2][o2], rid.mag[m2][o2])
def rsig(a):
    a = a[np.isfinite(a)]
    return 1.4826 * np.median(np.abs(a - np.median(a))) if len(a) > 50 else np.nan
print(f"{base['name']}: fit stars {len(fit)} (zp off), centre ({xc:.0f},{yc:.0f}); MS ref {ms_lo}-{ms_hi}, "
      f"SGB box colour {sc_lo:.3f}-{sc_hi:.3f} mag {sm_lo:.2f}-{sm_hi:.2f}; build {time.time()-t0:.0f}s")
# [4] colour-offset map significance
sel = (v > ms_lo) & (v < ms_hi)
res = c[sel] - ms_c(v[sel])
nb = 12 if sel.sum() > 20000 else (8 if sel.sum() > 5000 else 6)
fx, fy = x[sel], y[sel]
xe, ye = np.linspace(fx.min(), fx.max(), nb + 1), np.linspace(fy.min(), fy.max(), nb + 1)
med, err = np.full((nb, nb), np.nan), np.full((nb, nb), np.nan)
ix, iy = np.clip(np.digitize(fx, xe) - 1, 0, nb - 1), np.clip(np.digitize(fy, ye) - 1, 0, nb - 1)
for p in range(nb):
    for q in range(nb):
        mm = (ix == p) & (iy == q)
        if mm.sum() >= 40:
            med[q, p] = np.median(res[mm]); err[q, p] = 1.25 * rsig(res[mm]) / np.sqrt(mm.sum())
ok = np.isfinite(med)
chi2 = np.nansum(((med - np.nanmedian(med)) / err) ** 2) / ok.sum()
print(f"[4] {sel.sum()} MS ref stars, {nb}x{nb} map, {ok.sum()} cells: cell-median scatter {np.nanstd(med):.4f} vs noise "
      f"{np.nanmedian(err):.4f}; reduced chi2 {chi2:.1f}")
# [5] SGB F606W offset vs local MS colour offset
h = 0.01
MS = sel & (r > 300)
SG = (c > sc_lo) & (c < sc_hi) & (v > sm_lo) & (v < sm_hi) & (np.abs(v - sgb_v(c)) < 0.2) & (r > 400)
s_ms = np.median((ms_c(v[MS] + h) - ms_c(v[MS] - h)) / (2 * h))
s_sg = np.median((sgb_v(c[SG] + h) - sgb_v(c[SG] - h)) / (2 * h))
ms_res = c[MS] - ms_c(v[MS])
tree = cKDTree(np.column_stack([x[MS], y[MS]]))
pred = {k: (k - s_sg) / (1 - s_ms * k) for k in (2.8, 1.0, 0.57, 0.0)}
print(f"[5] {SG.sum()} SGB stars, {MS.sum()} MS stars; ridge slopes dcol/dV (MS) {s_ms:.4f}, dV/dcol (SGB) {s_sg:.2f}; "
      "predicted slope: k=2.8 {:.2f}, k=1 {:.2f}, k=0.57 {:.2f}, k=0 {:.2f}".format(pred[2.8], pred[1.0], pred[0.57], pred[0.0]))
rs = np.random.RandomState(0)
for K in (100, 150, 300):
    if K > MS.sum() // 3:
        continue
    _, idx = tree.query(np.column_stack([x[SG], y[SG]]), k=K)
    dc = np.median(ms_res[idx], axis=1)
    dv = v[SG] - sgb_v(c[SG])
    def fitline(ii):
        q = np.quantile(dc[ii], np.linspace(0, 1, 9))
        b = np.clip(np.digitize(dc[ii], q[1:-1]), 0, 7)
        X = np.array([np.median(dc[ii][b == j]) for j in range(8)])
        Y = np.array([np.median(dv[ii][b == j]) for j in range(8)])
        return np.polyfit(X, Y, 1)[0]
    sl = fitline(np.arange(len(dc)))
    bs = np.array([fitline(rs.randint(0, len(dc), len(dc))) for _ in range(300)])
    noise = 1.25 * rsig(ms_res) / np.sqrt(K)
    att = (np.var(dc) - noise ** 2) / np.var(dc)
    slc = sl / att if att > 0.05 else np.nan
    k_est = (slc + s_sg) / (1 + s_ms * slc)
    klo = ((sl - bs.std()) / att + s_sg) / (1 + s_ms * (sl - bs.std()) / att) if att > 0.05 else np.nan
    khi = ((sl + bs.std()) / att + s_sg) / (1 + s_ms * (sl + bs.std()) / att) if att > 0.05 else np.nan
    print(f"    K {K}: local colour offset rms {np.std(dc):.4f} (noise {noise:.4f}, attenuation {att:.2f}); slope {sl:.2f} +/- {bs.std():.2f}, "
          f"noise-corrected {slc:.2f} -> k = {k_est:.2f} (1-sigma {klo:.2f} .. {khi:.2f})")
# the applied map (production setting)
C2 = context(Setup(**base))
corr = C2.zp_map
keep_fit = C2.ast._args[0]
print(f"[6] production zp map (zp_mag_frac {base['zp_mag_frac']}): all raw stars corr median {np.median(corr):+.4f}, "
      f"rms {np.std(corr):.4f}, robust {rsig(corr):.4f}, 1-99% {np.percentile(corr,1):+.4f}..{np.percentile(corr,99):+.4f}; "
      f"F606W shift rms {base['zp_mag_frac']*np.std(corr):.4f}; fit stars {len(keep_fit)} (zp off {len(fit)}); total {time.time()-t0:.0f}s")
