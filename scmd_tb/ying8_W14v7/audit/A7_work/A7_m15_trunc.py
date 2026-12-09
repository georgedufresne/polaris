"""M15: what the truncated Files_from_Martin/M15_data/M15.dat loses inside the fit window, compared with the full ACS
catalogue (NGC7078R.RDVIQ.cal.adj.zpt). Fit stars rebuilt with the production pipeline (ridge cut + zp map)."""
import time
import numpy as np
import pandas as pd
from A7_common import setup, fit_stars, radius, robust_sigma

t0 = time.time()
FULL = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/acs/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt"
s = setup("M15")
lo, hi = s.sgb_v - 2, s.sgb_v + 2
rt, kt, rct = fit_stars(s)                    # truncated (production)
rf, kf, rcf = fit_stars(s, raw_path=FULL)     # full catalogue
print(f"rows: truncated {len(rt)}, full {len(rf)}; missing {len(rf) - len(rt)} ({(len(rf) - len(rt)) / len(rf):.1%})")
n_t = int((kt & (rt.v > lo) & (rt.v < hi)).sum()); n_f = int((kf & (rf.v > lo) & (rf.v < hi)).sum())
print(f"fit stars in window {lo:.2f}-{hi:.2f}: truncated {n_t}, full {n_f}; missing {n_f - n_t} ({(n_f - n_t) / n_f:.1%})")
# which rows of the full file are missing: index >= len(rt) - 1 (the last truncated row is partial)
miss = np.zeros(len(rf), bool); miss[len(rt) - 1:] = True
fitf = kf & (rf.v > lo) & (rf.v < hi)
print(f"full-catalogue fit stars in the missing rows: {int((fitf & miss).sum())}")
# positions
rr, cen = radius(rf.x.values, rf.y.values)
print(f"centre (mean of stars within 200 px of 3000,3000): {cen[0]:.1f}, {cen[1]:.1f}")
print(f"missing rows: y range {rf.y[miss].min():.0f}-{rf.y[miss].max():.0f}, x range {rf.x[miss].min():.0f}-{rf.x[miss].max():.0f}")
print(f"kept rows: y max {rf.y[~miss].max():.0f}; rows sorted by y? {np.all(np.diff(rf.y.values[:len(rt)-1]) >= -1e9)}")
# is the file ordered by y?  fraction of consecutive rows with increasing y
dy = np.diff(rf.y.values)
print(f"consecutive rows: y increasing in {np.mean(dy >= 0):.1%}; max y of first 231845 rows {rf.y.values[:231845].max():.1f};"
      f" min y of missing rows {rf.y.values[231845:].min():.1f}")
# y-threshold: fraction of stars with y > Y that are missing
for Y in (3000, 3300, 3500, 4000, 4500):
    m = rf.y.values > Y
    print(f"  y > {Y}: {m.sum()} stars, missing share {miss[m].mean():.3f}")
# radial distribution of fit stars, missing vs all
edges = np.array([0, 100, 200, 400, 600, 800, 1200, 1600, 2000, 2500, 3000, 4500])
h_all = np.histogram(rr[fitf], edges)[0]; h_miss = np.histogram(rr[fitf & miss], edges)[0]
print("radius bin (px) | full fit stars | missing | missing share")
for a, b, n1, n2 in zip(edges[:-1], edges[1:], h_all, h_miss):
    print(f"  {a:5.0f}-{b:5.0f} | {n1:6d} | {n2:6d} | {n2 / max(n1, 1):.3f}")
print(f"median radius: full fit stars {np.median(rr[fitf]):.0f}, missing {np.median(rr[fitf & miss]):.0f}, kept {np.median(rr[fitf & ~miss]):.0f}")
# CMD: colour offsets from the full ridge (after the zp map of the full run) and before it
o = np.argsort(rcf.ridge.mag)
def off(df, col_vi, col_v, m):
    return df[col_vi].values[m] - np.interp(df[col_v].values[m], rcf.ridge.mag[o], rcf.ridge.color[o])
print("F606W bin | n missing | median colour offset (missing - kept), raw / zp-corrected | robust width kept / missing (corrected)")
for a in np.arange(lo, hi, 0.5):
    mb = fitf & (rf.v > a) & (rf.v < a + 0.5)
    if (mb & miss).sum() < 20:
        continue
    d_raw_m, d_raw_k = off(rf, "vi0", "v0", mb & miss), off(rf, "vi0", "v0", mb & ~miss)
    d_m, d_k = off(rf, "vi", "v", mb & miss), off(rf, "vi", "v", mb & ~miss)
    print(f"  {a:.2f}-{a + 0.5:.2f} | {int((mb & miss).sum()):5d} | {np.median(d_raw_m) - np.median(d_raw_k):+.4f} / "
          f"{np.median(d_m) - np.median(d_k):+.4f} | {robust_sigma(d_k):.4f} / {robust_sigma(d_m):.4f}")
# luminosity function of missing vs kept: fraction of fit stars per 0.5 mag
lf_m = np.histogram(rf.v[fitf & miss], np.arange(lo, hi + 0.01, 0.5))[0]; lf_k = np.histogram(rf.v[fitf & ~miss], np.arange(lo, hi + 0.01, 0.5))[0]
print("LF share per 0.5 mag (kept / missing):", np.round(lf_k / lf_k.sum(), 3), np.round(lf_m / lf_m.sum(), 3))
# zp map in the missing region (from the full run)
print(f"zp map (full run): rms all {np.std(rf['corr'][fitf]):.4f}, mean missing {rf['corr'][fitf & miss].mean():+.4f}, mean kept {rf['corr'][fitf & ~miss].mean():+.4f}")
print(f"zp map (truncated run, production): rms {np.std(rt['corr'][kt & (rt.v > lo) & (rt.v < hi)]):.4f}, mean {rt['corr'][kt & (rt.v > lo) & (rt.v < hi)].mean():+.4f}")
# ridges: truncated vs full, colour difference on the MS / RGB and SGB magnitude
ot = np.argsort(rct.ridge.mag)
for a, b, lab in ((s.sgb_v + 0.4, s.sgb_v + 2.0, "MS"), (s.sgb_v - 2.0, s.sgb_v - 0.6, "RGB")):
    vv = np.linspace(a, b, 50)
    dc = np.interp(vv, rct.ridge.mag[ot], rct.ridge.color[ot]) - np.interp(vv, rcf.ridge.mag[o], rcf.ridge.color[o])
    print(f"ridge colour truncated - full, {lab} {a:.2f}-{b:.2f}: median {np.median(dc):+.4f}, max |d| {np.abs(dc).max():.4f}")
# radial distribution the model uses (radial_source = raw): same loose band as pipeline.py lines 338-349
fl = pd.read_csv(s.fiducial)
fv, fi = fl["v"].values, (fl["v"] - fl["vi"]).values
ov, oi = np.argsort(fv), np.argsort(fi)
def radial_stars(df):
    v0, i0 = df["v0"].values, (df["v0"] - df["vi0"]).values
    vn, inn = np.interp(i0, fi[oi], fv[oi]), np.interp(v0, fv[ov], fi[ov])
    m = (np.abs(v0 - vn) < 0.3) & (np.abs(i0 - inn) < 0.3) & (v0 >= lo - 1) & (v0 <= hi + 1)
    for (c_lo, c_hi), (m_lo, m_hi) in s.ridge_exclude:
        c0 = v0 - i0
        m &= ~((c0 >= c_lo) & (c0 <= c_hi) & (v0 >= m_lo) & (v0 <= m_hi))
    return m
mt, mf = radial_stars(rt), radial_stars(rf)
rt_r, _ = radius(rt.x.values, rt.y.values)
print(f"radial stars: truncated {mt.sum()}, full {mf.sum()}; median radius {np.median(rt_r[mt]):.0f} vs {np.median(rr[mf]):.0f}")
for q in (10, 25, 50, 75, 90):
    print(f"  radius percentile {q}: truncated {np.percentile(rt_r[mt], q):.0f}, full {np.percentile(rr[mf], q):.0f}")
print(f"done in {time.time() - t0:.0f} s")
