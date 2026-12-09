#!/usr/bin/env python3
"""NGC 4147, cocoef >= 1 runs (the half Ying's fit uses): (1) W minus his isochrone features at the same physics and age;
(2) age signal: each run's 14.0 Gyr isochrone shifted in colour (reddening) and F606W (distance) onto its 12.4 Gyr one
over the fit window; the leftover mismatch is the age information a fit can use. Colour axis scaled x 6.7 (the ridge
cut's normalisation, colour range ~0.6 vs F606W ~4).   -> tests/age_signal_4147.txt"""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
src = open(f"{E}/tests/medoid_4147.py").read().split("def perp_bands_simple")[0]
exec(src.replace('OUT = open(f"{E}/tests/medoid_4147.txt", "w")', 'OUT = open("/dev/null", "w")'))
SCALE, WIN = 6.7, (1.4, 5.2)

def curve(mass, c, m814):
    o = np.argsort(mass); c = np.asarray(c)[o]; m = (np.asarray(m814) + c)[o]
    t = int(np.argmin(m)); c, m = c[:t + 1], m[:t + 1]
    s = (m > WIN[0] - 0.6) & (m < WIN[1] + 0.6)
    return c[s], m[s]

def dense(c, m, n=3000):
    s = np.r_[0, np.cumsum(np.hypot(np.diff(c) * SCALE, np.diff(m)))]; u = np.linspace(0, s[-1], n)
    return np.column_stack([np.interp(u, s, c) * SCALE, np.interp(u, s, m)])

def residual(young, old):
    ref = cKDTree(dense(*young)); c, m = old; w = (m > WIN[0]) & (m < WIN[1])
    p0 = np.column_stack([c[w] * SCALE, m[w]])[::2]
    f = lambda dc, dm: np.sqrt(np.mean(ref.query(p0 + [dc * SCALE, dm])[0] ** 2))
    best = min(((f(dc, dm), dc, dm) for dc in np.arange(-0.06, 0.061, 0.01) for dm in np.arange(-0.6, 0.01, 0.05)))
    for step_c, step_m in ((0.002, 0.01), (0.0005, 0.002)):
        _, c0, m0 = best
        best = min(((f(dc, dm), dc, dm) for dc in c0 + step_c * np.arange(-5, 6) for dm in m0 + step_m * np.arange(-5, 6)))
    return best

def feats(mass, c, m814):
    o = np.argsort(mass); mass, c = mass[o], np.asarray(c)[o]; m = (np.asarray(m814) + c)[o]
    i = int(np.argmin(np.where(mass < 1.2, c, 9))); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    s = (m > m[i] + 0.5) & (m < m[i] + 2.5); oo = np.argsort(m[s])
    ms = np.mean(np.interp(np.linspace(m[i] + 0.6, m[i] + 2.4, 40), m[s][oo], c[s][oo]))
    return dict(to_c=c[i], to_m=m[i], sgb_m=m[j], gap=m[i] - m[j], ms_c=ms)

good = [r for r in RUNS if H5[f"{r}/var/block0_values"][0, 20] >= 1.0][::4]
rows = []
for r in good:
    try:
        W = {a: w_block(r, a) for a in (12.4, 14.0)}; Y = {a: y_block(r, a) for a in (12.4, 14.0)}
        rw = residual(curve(*W[12.4]), curve(*W[14.0])); ry = residual(curve(*Y[12.4]), curve(*Y[14.0]))
        fw = {a: feats(*W[a]) for a in W}; fy = {a: feats(*Y[a]) for a in Y}
    except Exception:
        continue
    rows.append(dict(run=r, w_res=rw[0], w_dc=rw[1], w_dm=rw[2], y_res=ry[0], y_dc=ry[1], y_dm=ry[2],
                     **{f"w_{k}_{a}": v for a in fw for k, v in fw[a].items()}, **{f"y_{k}_{a}": v for a in fy for k, v in fy[a].items()}))
d = pd.DataFrame(rows)
out = [f"NGC 4147, {len(d)} cocoef >= 1 runs (the half Ying's fit uses), the same runs in W and in his isochrones.", "",
       "1) W minus his, same physics and age (median, 16-84%):"]
for a in (12.4, 14.0):
    for k, lab in (("to_c", "turnoff colour"), ("ms_c", "MS colour (TO+0.6..2.4)"), ("to_m", "turnoff F606W"),
                   ("sgb_m", "subgiant point F606W"), ("gap", "turnoff - subgiant (F606W)")):
        x = d[f"w_{k}_{a}"] - d[f"y_{k}_{a}"]
        out.append(f"   {a} Gyr {lab:28s} {x.median():+.4f}  ({x.quantile(.16):+.4f} {x.quantile(.84):+.4f})")
out += ["", "   change from 12.4 to 14.0 Gyr (median):"]
for k, lab in (("to_c", "turnoff colour"), ("to_m", "turnoff F606W"), ("sgb_m", "subgiant F606W"), ("gap", "turnoff - subgiant"), ("ms_c", "MS colour")):
    out.append(f"   {lab:22s} W {(d[f'w_{k}_14.0'] - d[f'w_{k}_12.4']).median():+.4f}   his {(d[f'y_{k}_14.0'] - d[f'y_{k}_12.4']).median():+.4f}")
out += ["", "2) Age signal: 14.0 Gyr isochrone shifted in colour and F606W onto the 12.4 Gyr one, fit window only:",
        f"   leftover RMS (scaled units): W median {d.w_res.median():.4f}, his {d.y_res.median():.4f}; "
        f"W / his per run, median {(d.w_res / d.y_res).median():.2f}; W smaller in {(d.w_res < d.y_res).mean():.0%} of runs",
        f"   best shift: W dE {d.w_dc.median():+.4f}, dmu {d.w_dm.median():+.3f};  his dE {d.y_dc.median():+.4f}, dmu {d.y_dm.median():+.3f}"]
open(f"{E}/tests/age_signal_4147.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
