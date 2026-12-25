#!/usr/bin/env python3
"""Star counts along the isochrone (luminosity function), W8 vs M. Ying, same sets (2026-12-25; follows iso_match.py, which
found the isochrone SHAPES agree once distance and reddening are free: W8 MIST best age 11.9 for his 12.0). The 2D KS also
sees how many stars sit where, i.e. the mass -> F606W mapping. For each set: the expected fraction of stars (dN/dm ~ m^-0.8,
the fit's slope) per 0.1 mag of F606W relative to the isochrone's own turnoff, over TO - 2.3 to TO + 1.7 (the KS range);
Ying at 12.0 Gyr vs W8 (masses are BC-independent; MIST BCs) at 9.0-17.0: the W8 age whose LF matches his best (chi2 on the
fractions, Poisson-like weights for M30's 8441 stars), and the region fractions (SGB+RGB < TO-0.5, TO -0.5..+0.6, MS) and TO masses.
    lf_match.py NSETS -> lf_match.txt, lf_match.csv"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import read_isochrones, read_dsep, select_age, BCTable  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
YING = f"{E8}/iso_ying/M30/{{run}}/ying_cmd.{{run}}"
W8 = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8/iso_m30w1000/{run}/isos/isochrones_example.txt"
BC = f"{E8}/inputs/bc/bc_mist_acs_wfc_fehm225.npz"
AGES = np.round(np.arange(9.0, 17.01, 0.1), 1)
EDGES = np.round(np.arange(-2.3, 1.701, 0.1), 2); NOBS = 8441; SLOPE = -0.8


def lf(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]; k = np.r_[True, np.diff(m) > 0]; m, v, c = m[k], v[k], c[k]
    mm = np.linspace(m.min(), m.max(), 20000); vv = np.interp(mm, m, v); cc = np.interp(mm, m, c)
    ok = (vv > 1.5) & (vv < 6.5); i = np.where(ok)[0][np.argmin(cc[ok])]; vto, mto = vv[i], mm[i]
    above = np.where(vv[i:] < vto - 2.3)[0]; end = i + above[0] if len(above) else len(mm)
    mm, vv = mm[:end], vv[:end]
    w = mm ** SLOPE * np.gradient(mm)
    h, _ = np.histogram(vv - vto, bins=EDGES, weights=w); h = h / h.sum()
    reg = [h[EDGES[:-1] < -0.5].sum(), h[(EDGES[:-1] >= -0.5) & (EDGES[:-1] < 0.6)].sum(), h[EDGES[:-1] >= 0.6].sum()]
    return h, reg, mto


def one(r):
    out = dict(simulation_id=r)
    try:
        yi = read_dsep(YING.format(run=r)); _, d = select_age(yi, 12.0, True)
        hy, ry, my = lf(d.initial_mass.values, d.F606W.values, (d.F606W - d.F814W).values)
        out.update(y_rgb=ry[0], y_to=ry[1], y_ms=ry[2], y_mto=my)
        wi = read_isochrones(W8.format(run=r)); bc = BCTable(BC); best = (np.inf, None)
        for a in AGES:
            try:
                q = select_age(wi, a, True)[1]
            except Exception:
                continue
            ab = bc.absolute(q); hw, rw, mw = lf(q.initial_mass.values, ab["F606W"], ab["F606W"] - ab["F814W"])
            chi = np.sum((hw - hy) ** 2 / np.maximum(hy, 1e-4)) * NOBS
            if abs(a - 12.0) < 1e-6:
                out.update(w12_rgb=rw[0], w12_to=rw[1], w12_ms=rw[2], w12_mto=mw, chi12=chi)
            if chi < best[0]:
                best = (chi, a, rw)
        out.update(lf_age=best[1], chi_best=best[0], wb_rgb=best[2][0], wb_to=best[2][1], wb_ms=best[2][2])
    except Exception as e:
        out["err"] = str(e)[:80]
    return out


def main(n):
    from multiprocessing import Pool
    runs = sorted(int(r) for r in os.listdir(f"{E8}/iso_ying/M30") if r.isdigit())
    runs = sorted(np.random.default_rng(1).choice(runs, min(n, len(runs)), replace=False).tolist())
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))) as pool:
        x = pd.DataFrame(pool.map(one, runs)).set_index("simulation_id")
    x.to_csv(f"{HERE}/lf_match.csv")
    a = x.lf_age.dropna(); q = np.percentile(a, [16, 50, 84])
    out = [f"M30, {len(x)} sets (same as iso_match.py): luminosity function relative to the TO (dN/dm ~ m^{SLOPE}), Ying 12.0 Gyr vs W8",
           f"  W8 age whose LF matches Ying's 12.0 Gyr LF: median {q[1]:.2f} (16-84% {q[0]:.2f}-{q[2]:.2f}), mean {a.mean():.2f}; >= 14.5 Gyr {np.mean(a >= 14.5):.0%}",
           f"  chi2 (8441 stars) of W8 12.0 vs Ying 12.0: median {x.chi12.median():.0f}; at the best W8 age: median {x.chi_best.median():.0f}",
           f"  star fractions SGB+RGB / TO / MS:  Ying 12.0 {x.y_rgb.mean():.3f} / {x.y_to.mean():.3f} / {x.y_ms.mean():.3f};  "
           f"W8 12.0 {x.w12_rgb.mean():.3f} / {x.w12_to.mean():.3f} / {x.w12_ms.mean():.3f};  W8 at its best age {x.wb_rgb.mean():.3f} / {x.wb_to.mean():.3f} / {x.wb_ms.mean():.3f}",
           f"  TO mass at 12.0 Gyr: Ying {x.y_mto.mean():.4f}, W8 {x.w12_mto.mean():.4f} Msun (W8 - Ying {1000 * (x.w12_mto - x.y_mto).mean():+.1f} +- {1000 * (x.w12_mto - x.y_mto).std():.1f} mMsun)"]
    txt = "\n".join(out); open(f"{HERE}/lf_match.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
