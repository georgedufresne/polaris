"""Colour zero-point map per cluster: its size and mean on the fit stars, and the F606W share k (zp_mag_frac) measured
per cluster with the per-star test of m15_errchain/diag/diag3.py (SGB F606W offset vs the local upper-MS colour offset of
the K nearest MS stars; slope = (k - s_sg) / (1 - s_ms k)), on the uncorrected photometry.  M15 gave 0.57, 47 Tuc 0.08."""
import numpy as np
from scipy.spatial import cKDTree
from A7_common import setup, fit_stars, radius, robust_sigma

for cl in ["M15", "47Tuc", "M30", "M55", "NGC4147", "NGC5053", "NGC5466", "NGC6362"]:
    s = setup(cl)
    raw, keep, rc = fit_stars(s)                    # production (zp-corrected) -> map values in raw["corr"]
    lo, hi = s.sgb_v - 2, s.sgb_v + 2
    f = keep & (raw.v > lo) & (raw.v < hi)
    corr = raw["corr"].values
    sgbm = f & (np.abs(raw.v - s.sgb_v) < 0.3)
    print(f"== {cl}: zp map on fit stars: mean {corr[f].mean():+.4f}, median {np.median(corr[f]):+.4f}, rms {corr[f].std():.4f}, "
          f"5-95% {np.percentile(corr[f], 5):+.4f}..{np.percentile(corr[f], 95):+.4f}; SGB +-0.3 mean {corr[sgbm].mean():+.4f}; "
          f"mean F606W shift applied {(-s.zp_mag_frac * corr[f]).mean():+.5f} (frac {s.zp_mag_frac})")
    # per-star k test on the uncorrected photometry
    r0, k0, rc0 = fit_stars(s, zp_correct=False)
    v, c, x, y = r0.v.values, r0.vi.values, r0.x.values, r0.y.values
    rr, _ = radius(x, y)
    rid = rc0.ridge
    to = rid.color.min(); vto = rid.mag[np.argmin(rid.color)]
    m1 = rid.mag > s.sgb_v + 0.6; o1 = np.argsort(rid.mag[m1])
    ms_c = lambda V: np.interp(V, rid.mag[m1][o1], rid.color[m1][o1])
    m2 = (rid.mag < vto) & (rid.mag > s.sgb_v - 0.5) & (rid.color > to + 0.03) & (rid.color < to + 0.16); o2 = np.argsort(rid.color[m2])
    sgb_v = lambda col: np.interp(col, rid.color[m2][o2], rid.mag[m2][o2])
    h = 0.01
    rcut = 300 if cl in ("M15", "47Tuc") else 0
    MS = k0 & (v > s.sgb_v + 0.75) & (v < s.sgb_v + 2.0) & (rr > rcut)
    SG = k0 & (c > to + 0.045) & (c < to + 0.15) & (v < vto) & (np.abs(v - sgb_v(c)) < 0.2) & (rr > rcut + 100)
    s_ms = np.median((ms_c(v[MS] + h) - ms_c(v[MS] - h)) / (2 * h))
    s_sg = np.median((sgb_v(c[SG] + h) - sgb_v(c[SG] - h)) / (2 * h))
    ms_res = c[MS] - ms_c(v[MS])
    tree = cKDTree(np.column_stack([x[MS], y[MS]]))
    K = 100 if MS.sum() > 5000 else 50
    _, idx = tree.query(np.column_stack([x[SG], y[SG]]), k=K)
    dc = np.median(ms_res[idx], axis=1)
    dv = v[SG] - sgb_v(c[SG])
    def fitline(ii):
        q = np.quantile(dc[ii], np.linspace(0, 1, 9))
        b = np.clip(np.digitize(dc[ii], q[1:-1]), 0, 7)
        X = np.array([np.median(dc[ii][b == j]) for j in range(8)]); Y = np.array([np.median(dv[ii][b == j]) for j in range(8)])
        return np.polyfit(X, Y, 1)[0]
    rs = np.random.RandomState(0)
    sl = fitline(np.arange(len(dc)))
    bs = np.array([fitline(rs.randint(0, len(dc), len(dc))) for _ in range(300)])
    noise = 1.25 * robust_sigma(ms_res) / np.sqrt(K)
    att = max((np.var(dc) - noise ** 2) / np.var(dc), 0.05)
    slc = sl / att
    kk = lambda S: (S + s_sg) / (1 + S * s_ms)
    lo_k, hi_k = kk(slc - bs.std() / att), kk(slc + bs.std() / att)
    print(f"   k test: {SG.sum()} SGB, {MS.sum()} MS stars, K {K}; local colour offset rms {np.std(dc):.4f} (noise {noise:.4f}); "
          f"slopes MS dcol/dV {s_ms:.4f}, SGB dV/dcol {s_sg:.2f}; slope {sl:.2f} +- {bs.std():.2f}, noise-corrected {slc:.2f} "
          f"-> k = {kk(slc):.2f} (1-sigma {min(lo_k, hi_k):.2f}..{max(lo_k, hi_k):.2f}); predicted slopes k=0: {-s_sg:.2f}, k=1: {(1 - s_sg) / (1 - s_ms):.2f}")
