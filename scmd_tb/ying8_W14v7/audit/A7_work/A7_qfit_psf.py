"""PSF-mismatch test (Ying 2025 sect. 4.1 / Milone et al. 2012 sect. 3.2): artificial stars are measured with the PSF that
made them, real stars are not, so real stars should have worse PSF-fit quality (qfit) than artificial stars at the same
magnitude and radius.  Compare qfitV, qfitI of the real MS fit stars (F606W SGB+0.6..+1.9) with recovered ASTs of the same
input F606W range, matched in radius quartiles; and the AST colour-error width vs the observed-minus-model width excess."""
import numpy as np
import pandas as pd
from A7_common import setup, fit_stars, radius, robust_sigma
ACS = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/acs"
D = {"M15": ("NGC7078.M15", "NGC7078"), "47Tuc": ("NGC0104.47T", "NGC0104"), "M30": ("NGC7099.M30", "NGC7099"),
     "M55": ("NGC6809.M55", "NGC6809"), "NGC4147": ("NGC4147", "NGC4147"), "NGC5053": ("NGC5053", "NGC5053"),
     "NGC5466": ("NGC5466", "NGC5466"), "NGC6362": ("NGC6362", "NGC6362")}
print("cluster | r quartile (px) | qfitV median real / AST | qfitI real / AST | AST colour-error width | real MS width")
for cl, (d, n) in D.items():
    s = setup(cl)
    raw, keep, rc = fit_stars(s)
    q = pd.read_csv(s.obs_raw, sep=r"\s+", usecols=["qfitV", "qfitI"]).iloc[:len(raw)]
    rr, cen = radius(raw.x.values, raw.y.values)
    o = np.argsort(rc.ridge.mag)
    off = raw.vi.values - np.interp(raw.v.values, rc.ridge.mag[o], rc.ridge.color[o])
    lo, hi = s.sgb_v + 0.6, s.sgb_v + 1.9
    ms = keep & (raw.v.values > lo) & (raw.v.values < hi)
    a = f"{ACS}/{d}/final/ARTS"
    inp = np.loadtxt(f"{a}/ARTSTAR.LIST", comments="#", usecols=(0, 1, 2, 3))
    out = np.loadtxt(f"{a}/{n}A.XYVIQ", usecols=(0, 1, 2, 3, 14, 15))
    inp = inp[:len(out)]
    rec = (np.hypot(inp[:, 0] - out[:, 0], inp[:, 1] - out[:, 1]) < 0.5) & (np.abs(inp[:, 2] - out[:, 2]) < 0.75) & (np.abs(inp[:, 3] - out[:, 3]) < 0.75)
    V = inp[:, 2] + s.zp_v
    ra = np.hypot(inp[:, 0] - cen[0], inp[:, 1] - cen[1])
    am = rec & (V > lo) & (V < hi)
    cerr = (inp[:, 2] - out[:, 2]) - (inp[:, 3] - out[:, 3])
    edges = np.percentile(rr[ms], [0, 25, 50, 75, 100])
    for r0, r1 in zip(edges[:-1], edges[1:]):
        mr = ms & (rr >= r0) & (rr <= r1)
        ma = am & (ra >= r0) & (ra <= r1)
        print(f"{cl:8s} | {r0:5.0f}-{r1:5.0f} | {np.median(q.qfitV.values[mr]):.3f} / {np.median(out[ma, 4]):.3f} | "
              f"{np.median(q.qfitI.values[mr]):.3f} / {np.median(out[ma, 5]):.3f} | {robust_sigma(cerr[ma]):.4f} (n {ma.sum()}) | {robust_sigma(off[mr]):.4f} (n {mr.sum()})")
