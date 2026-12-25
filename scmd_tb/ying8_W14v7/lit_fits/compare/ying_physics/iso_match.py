#!/usr/bin/env python3
"""The gap between the isochrones, set by set, without data (2026-12-25; user: "really you have to help me explain the gap
between the isochrones"). For each M30 set: M. Ying's isochrone at 12.0 Gyr (his Zenodo files) is the target; the W8
isochrone of the SAME set (same var file) at each age 9.0-17.0 is shifted in magnitude (dV: distance) and colour (dC:
reddening) to match it best; the best age = how old W8 has to be to look like his 12 Gyr isochrone of the same physics.
Match: Ying's points in the fit range (F606W from TO - 2.3 to TO + 1.7, i.e. the KS window around the SGB), each scored
by its scaled distance to the (densely resampled) shifted W8 curve, sigma colour 0.01, sigma F606W 0.05; two weightings:
"stars" (each point weighted by the number of stars it represents, Ying's dN/dm with the fit's slope -0.8, so the main
sequence dominates as in the data) and "shape" (equal weight per unit arc length along the isochrone).
Cases: W8 with MIST BCs (production), W8 with V&C BCs (Ying's colour system, M30 table), and Ying vs Ying (check: must
return 12.0, dV = dC = 0).
    iso_match.py NSETS [T0]  -> iso_match.csv/.txt (T0 = 12), iso_match_<T0>.csv/.txt otherwise
2026-12-25: T0 = 16.8 (where the W8/H8 full-grid fits sit) asks the same question at old ages."""
import os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import minimize
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import read_isochrones, read_dsep, select_age, BCTable  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
YING = f"{E8}/iso_ying/M30/{{run}}/ying_cmd.{{run}}"
W8 = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8/iso_m30w1000/{run}/isos/isochrones_example.txt"
BCS = {"W8 MIST": f"{E8}/inputs/bc/bc_mist_acs_wfc_fehm225.npz", "W8 V&C": f"{E8}/inputs/bc/bc_vcs_acs_wfc_M30.npz"}
T0 = 12.0
AGES = np.round(np.arange(9.0, 17.01, 0.1), 1)          # W8 grid tops out at 17.0
SC, SV, SLOPE = 0.01, 0.05, -0.8


def curve(m, v, c, n=3000):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    keep = np.r_[True, np.diff(m) > 0]; m, v, c = m[keep], v[keep], c[keep]
    mm = np.linspace(m.min(), m.max(), n)
    return mm, np.interp(mm, m, v), np.interp(mm, m, c)


def target(m, v, c):
    mm, vv, cc = curve(m, v, c, 4000)
    ok = (vv > 1.5) & (vv < 6.5); i = np.where(ok)[0][np.argmin(cc[ok])]; vto = vv[i]
    above = np.where(vv[i:] < vto - 2.3)[0]                      # stop where the RGB leaves the range (no later phases)
    end = i + above[0] if len(above) else len(mm)
    sel = (vv >= vto - 2.3) & (vv <= vto + 1.7) & (np.arange(len(mm)) < end)
    mm, vv, cc = mm[sel], vv[sel], cc[sel]
    dm = np.gradient(mm); ws = mm ** SLOPE * dm; ws /= ws.sum()
    ds = np.hypot(np.gradient(cc) / SC, np.gradient(vv) / SV); wa = ds / ds.sum()
    return vv, cc, ws, wa, vto


def score(tree, vv, cc, w, dv, dc):
    d, _ = tree.query(np.column_stack([(cc - dc) / SC, (vv - dv) / SV]))
    return float(np.sum(w * d ** 2))


def fit_one(tgt, model_rows):
    vv, cc, ws, wa, vto = tgt
    res = {}
    for wname, w in (("stars", ws), ("shape", wa)):
        best = (np.inf, None, None, None)
        for age, (m, v, c) in model_rows.items():
            mm, mv, mc = curve(m, v, c)
            tree = cKDTree(np.column_stack([mc / SC, mv / SV]))
            ok = (mv > 1.5) & (mv < 6.5); i = np.where(ok)[0][np.argmin(mc[ok])]
            x0 = np.array([vto - mv[i], 0.0])
            f = lambda p: score(tree, vv, cc, w, p[0], p[1])
            r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=400))
            if r.fun < best[0]:
                best = (r.fun, age, r.x[0], r.x[1])
        res[wname] = best
    return res


def one(r):
    out = dict(simulation_id=r)
    try:
        yi = read_dsep(YING.format(run=r))
        _, d = select_age(yi, T0, True)
        tgt = target(d.initial_mass.values, d.F606W.values, (d.F606W - d.F814W).values)
        cases = {"Ying": {a: (lambda q: (q.initial_mass.values, q.F606W.values, (q.F606W - q.F814W).values))(select_age(yi, a, True)[1]) for a in AGES}}
        wi = read_isochrones(W8.format(run=r))
        for lab, bcf in BCS.items():
            bc = BCTable(bcf); cases[lab] = {}
            for a in AGES:
                try:
                    q = select_age(wi, a, True)[1]
                except Exception:
                    continue
                ab = bc.absolute(q); cases[lab][a] = (q.initial_mass.values, ab["F606W"], ab["F606W"] - ab["F814W"])
        for lab, rows in cases.items():
            for wname, (fun, age, dv, dc) in fit_one(tgt, rows).items():
                k = f"{lab}|{wname}"; out.update({f"{k}|age": age, f"{k}|dV": dv, f"{k}|dC": dc, f"{k}|chi": fun})
    except Exception as e:
        out["err"] = str(e)[:80]
    return out


def main(n):
    from multiprocessing import Pool
    runs = sorted(int(r) for r in os.listdir(f"{E8}/iso_ying/M30") if r.isdigit())
    runs = sorted(np.random.default_rng(1).choice(runs, min(n, len(runs)), replace=False).tolist())
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))) as pool:
        x = pd.DataFrame(pool.map(one, runs)).set_index("simulation_id")
    suf = "" if abs(T0 - 12.0) < 1e-9 else f"_{T0:.1f}"
    x.to_csv(f"{HERE}/iso_match{suf}.csv")
    out = [f"M30, {len(x)} sets (random, seed 1): the age at which each set's W8 isochrone best matches the same set's Ying {T0} Gyr isochrone "
           f"(shifts dV, dC free; sigma colour {SC}, F606W {SV}); errors: {int(x['err'].notna().sum()) if 'err' in x else 0}"]
    for lab in ("Ying", "W8 MIST", "W8 V&C"):
        for wname in ("stars", "shape"):
            k = f"{lab}|{wname}"
            if f"{k}|age" not in x:
                continue
            a = x[f"{k}|age"].dropna()
            q = np.percentile(a, [16, 50, 84])
            out.append(f"  {lab:8s} {wname:5s}: best age median {q[1]:5.2f} (16-84% {q[0]:5.2f}-{q[2]:5.2f}), mean {a.mean():5.2f}; "
                       f">= 14.5 Gyr {np.mean(a >= 14.5):4.0%}, at 17.0 {np.mean(a >= 16.95):4.0%}; dV {x[f'{k}|dV'].median():+.3f}, "
                       f"dC {x[f'{k}|dC'].median():+.3f}; chi2/pt median {x[f'{k}|chi'].median():.2f}")
    txt = "\n".join(out); open(f"{HERE}/iso_match{suf}.txt", "w").write(txt + "\n"); print(txt)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        T0 = float(sys.argv[2])
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
