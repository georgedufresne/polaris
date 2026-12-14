"""Step 3b: blending check for s3. For each matched star, the flux of all other ACS stars within 3" weighted by a Gaussian
seeing profile (sigma 0.45", i.e. FWHM ~1.06"), relative to the star's own flux, in F606W (c6) and F814W (c8). Ground-based
V-I of a blended star is biased toward the neighbours' colour; ACS resolves them. Residuals vs contamination, and the
RGB-TO statistic for c < 0.01 / 0.02 / 0.05 and by radius."""
import sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
import s3_acs_vs_stetson as s3
from bclib import sirianni_synth as S
st = pd.read_csv(f"{s3.OUT}/s3_acs_vs_stetson_stars.csv")
rows = []
out = []
for cl, (d, ngc, feh, ebv, prep) in s3.CL.items():
    a = s3.read_acs(d, ngc)
    ra0, dec0 = np.median(a.RA), np.median(a.Dec)
    ax, ay = s3.tangent(a.RA.values, a.Dec.values, ra0, dec0)
    t = cKDTree(np.column_stack([ax, ay]))
    g = st[st.cl == cl].copy()
    f6 = 10 ** (-0.4 * a.Vvega.values); f8 = 10 ** (-0.4 * a.Ivega.values)
    c6, c8, rad = [], [], []
    for i in g.acs_i.values.astype(int):
        nb = [n for n in t.query_ball_point([ax[i], ay[i]], 3.0) if n != i]
        r2 = (ax[nb] - ax[i]) ** 2 + (ay[nb] - ay[i]) ** 2
        w = np.exp(-r2 / (2 * 0.45 ** 2))
        c6.append(np.nansum(w * f6[nb]) / f6[i]); c8.append(np.nansum(w * f8[nb]) / f8[i])
        rad.append(np.hypot(ax[i], ay[i]))
    g["c6"], g["c8"], g["rad"] = c6, c8, rad
    # colour bias of a blend if the neighbour light had the star's own colour would be 0; use dc = -2.5log((1+c6)/(1+c8))
    g["dc_blend"] = -2.5 * np.log10((1 + g.c6) / (1 + g.c8))
    out.append(g)
g = pd.concat(out)
g.to_csv(f"{s3.OUT}/s3b_blend_stars.csv", index=False, float_format="%.5f")
print("median contamination c6 by phase:\n", g.groupby(["cl", "phase"]).c6.median().unstack().round(4))
print("\nSpearman r_S vs c6 within phase:")
from scipy.stats import spearmanr
for (cl, ph), x in g.groupby(["cl", "phase"]):
    if len(x) >= 8:
        rho, p = spearmanr(x.c6, x.r_S); print(f"  {cl:8s} {ph:3s} N={len(x):3d} rho={rho:+.2f} p={p:.3f}")
rng = np.random.default_rng(2)
def med_e(v):
    if len(v) < 3: return np.nan, np.nan
    return np.median(v), np.std([np.median(rng.choice(v, len(v))) for _ in range(2000)])
print("\nRGB - TO residual (median) vs contamination cut; columns r_S, r_MIST, r_MARCS:")
for cut in (1.0, 0.05, 0.02, 0.01):
    for cl in ("M30", "M55", "NGC4147"):
        x = g[(g.cl == cl) & (g.c6 < cut) & (g.c8 < cut)]
        s = []
        for r in ("r_S", "r_MIST", "r_MARCS"):
            a, ae = med_e(x[x.phase == "RGB"][r].values); b, be = med_e(x[x.phase == "TO"][r].values)
            s.append(f"{r} {a - b:+.4f}+-{np.hypot(ae, be):.4f}")
        print(f"  c<{cut:<5} {cl:8s} N_TO={(x.phase=='TO').sum():3d} N_RGB={(x.phase=='RGB').sum():3d}  TO r_S={med_e(x[x.phase=='TO'].r_S.values)[0]:+.4f}  " + "  ".join(s))
