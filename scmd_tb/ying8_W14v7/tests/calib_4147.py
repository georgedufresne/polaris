#!/usr/bin/env python3
"""NGC 4147 calibration-star weights (Ying et al. 2025 Eq. 4-5, Table 2: the two stars listed for M55 and NGC 4147,
HD103269 M_F606W 5.809 +- 0.004, F606W-F814W 0.581 +- 0.004 and HD108200 6.249 +- 0.005, 0.663 +- 0.006, both
[Fe/H] -1.83; chi2 summed over the two stars), recipe of ../../m15_calib_stars/calib_weights.py: chi2 = squared normalised
distance from the star to the isochrone curve, minimum over ages (here 10, 12, 14 and 16 Gyr; the lower MS at
M_F606W 6.25 hardly moves with age), w_cal = exp(-chi2 / 2). For W (MIST BCs, as the fit) and for Ying's isochrones,
then the existing strict posteriors reweighted by w_cal (production weights x w_cal, renormalised).
    -> tests/calib_4147.csv, tests/calib_4147.txt"""
import numpy as np, pandas as pd
E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
src = open(f"{E}/tests/medoid_4147.py").read().split("def perp_bands_simple")[0]
exec(src.replace('OUT = open(f"{E}/tests/medoid_4147.txt", "w")', 'OUT = open("/dev/null", "w")'))
STARS = {"HD103269": (5.809, 0.004, 0.581, 0.004), "HD108200": (6.249, 0.005, 0.663, 0.006)}


def chi2(mass, c, m814):
    """Sum over the stars of the squared normalised distance to the isochrone curve; also each star's colour offset
    (isochrone colour at the star's M_F606W minus the star)."""
    o = np.argsort(mass); c = np.asarray(c)[o]; v = (np.asarray(m814) + c)[o]
    s = (v > 4.5) & (v < 8.0); c, v = c[s], v[s]
    tot, dc = 0.0, []
    for M, sM, C, sC in STARS.values():
        x, y, x0, y0 = c / sC, v / sM, C / sC, M / sM
        ax_, ay, bx, by = x[:-1], y[:-1], x[1:], y[1:]
        dx, dy = bx - ax_, by - ay
        t = np.clip(((x0 - ax_) * dx + (y0 - ay) * dy) / np.maximum(dx * dx + dy * dy, 1e-30), 0, 1)
        tot += np.min((ax_ + t * dx - x0) ** 2 + (ay + t * dy - y0) ** 2)
        oo = np.argsort(v)
        dc.append(np.interp(M, v[oo], c[oo]) - C)
    return tot, dc[0], dc[1]


rows = []
for r in RUNS:
    rec = dict(run=r, cmix=H5[f"{r}/var/block0_values"][0, 3], feh=H5[f"{r}/var/block0_values"][0, 0])
    for lab, fn in (("w", w_block), ("y", y_block)):
        best = (np.inf, np.nan, np.nan)
        for a in (10.0, 12.0, 14.0, 16.0):
            try:
                best = min(best, chi2(*fn(r, a)))
            except Exception:
                pass
        rec[f"{lab}_chi2"], rec[f"{lab}_dcol"], rec[f"{lab}_dcol2"] = best
    rows.append(rec)
d = pd.DataFrame(rows)
d["w_cal"], d["y_cal"] = np.exp(-d.w_chi2 / 2), np.exp(-d.y_chi2 / 2)
d.to_csv(f"{E}/tests/calib_4147.csv", index=False)
out = [f"NGC 4147, {len(d)} runs, calibration stars HD103269 and HD108200 (chi2 summed; weight exp(-chi2/2), 2 dof)",
       f"colour offsets at the stars (isochrone - star), median: W HD103269 {d.w_dcol.median():+.4f}, HD108200 {d.w_dcol2.median():+.4f};  "
       f"Ying HD103269 {d.y_dcol.median():+.4f}, HD108200 {d.y_dcol2.median():+.4f}",
       f"W:    "
       f"runs with p > 0.05: {(d.w_cal > 0.05).mean():.0%}; median chi2 {d.w_chi2.median():.1f}",
       f"Ying: "
       f"runs with p > 0.05: {(d.y_cal > 0.05).mean():.0%}; median chi2 {d.y_chi2.median():.1f}",
       f"correlation of the colour offset with mixing length: W {np.corrcoef(d.cmix, d.w_dcol)[0,1]:+.2f}, Ying {np.corrcoef(d.cmix, d.y_dcol)[0,1]:+.2f}",
       "mixing length of the runs that pass (p > 0.05): W {:.2f} +- {:.2f}, Ying {:.2f} +- {:.2f} (all runs {:.2f} +- {:.2f})".format(
           d.cmix[d.w_cal > 0.05].mean(), d.cmix[d.w_cal > 0.05].std(), d.cmix[d.y_cal > 0.05].mean(), d.cmix[d.y_cal > 0.05].std(), d.cmix.mean(), d.cmix.std()), ""]
for fit, key in (("NGC4147", "w_cal"), ("NGC4147_yingiso", "y_cal")):
    p = pd.read_csv(f"{E}/fits/{fit}_refined/posterior_strict/posterior_weights.csv")
    wc = p.simulation_id.map(d.set_index("run")[key]).fillna(0).values
    for lab, w in (("CMD only (as reported)", p.P_KS_normalized.values), ("CMD x calibration star", p.P_KS_normalized.values * wc)):
        if w.sum() <= 0:
            out.append(f"{fit:16s} {lab}: no weight left"); continue
        w = w / w.sum(); m = np.sum(w * p.age_gyr); s = np.sqrt(np.sum(w * (p.age_gyr - m) ** 2))
        out.append(f"{fit:16s} {lab:24s} age {m:.2f} +- {s:.2f}   mu {np.sum(w * p.distance_modulus):.3f}   mixing length {np.sum(w * p.CMIXLA):.2f}   "
                   f"effective runs {1 / np.sum(pd.Series(w).groupby(p.simulation_id.values).sum() ** 2):.0f}")
open(f"{E}/tests/calib_4147.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
