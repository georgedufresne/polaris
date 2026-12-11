"""F11 verification: re-measure W vs DSEP4 (and Ying) turnoff/subgiant features with interpolated (sampling-robust)
definitions, their age derivatives, a 47 Tuc W-vs-DSEP4 control, and the correlation of the W-DSEP4 offset with opalcoef2.
Features (mass-sorted isochrone, MIST BCs of the fit for W/DSEP4, Ying's own mags):
  TO = bluest point brighter than M606_max - 0.5 (as A6 iso3way.py)
  gap  = M606(post-TO branch at c_TO+0.10, interpolated) - M606(TO)   [A6 definition, but interpolated]
  dV05 = M606(post-TO at c_TO+0.05) - M606(MS at c_TO+0.05)           [SGB height above MS at fixed colour; no TO-point mag]
  dV10 = same at +0.10
usage: gapcheck.py {M15|TUC} NRUNS"""
import os, sys
import numpy as np, pandas as pd, h5py
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A6_work")
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable, ISO_COLUMNS
from trunc_weight import w_block
F = "/dartfs-hpc/scratch/f007058"; S = f"{F}/scmd_tb"; G = f"{F}/emul_W14/gc_v7"
cl, nr = sys.argv[1], int(sys.argv[2])
if cl == "M15":
    key = "m15w1000"; bc = f"{S}/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz"; dpath = f"{F}/M15/iso_dsep4mc/{{}}/isos/isochrones_example.txt"
    varp = f"{G}/m15_1000/var/varfeh-227."; ages = (12.4, 13.4, 14.4); h5 = h5py.File(f"{F}/M15/zenodo_ying2025/M15_MC_iso.h5", "r")
else:
    key = "47tuc"; bc = f"{S}/tuc_grid_v3/code/data/47tuc/bc_mist_acs_wfc_fehm075.npz"; dpath = f"{S}/tuc_iso_d4v2_mcfix/{{}}/isos/isochrones_example.txt"
    varp = f"{S}/tuc_d4v2_build/var/varfeh-077."; ages = (11.0, 12.0, 13.0); h5 = None
BC = BCTable(bc)

def cross(v, c, idx, target):
    """first index along idx where c >= target; linear interpolation in colour"""
    k = np.nonzero(c[idx] >= target)[0]
    if not len(k) or k[0] == 0: return np.nan
    j1, j0 = idx[k[0]], idx[k[0] - 1]
    f = (target - c[j0]) / (c[j1] - c[j0]); return v[j0] + f * (v[j1] - v[j0])

def feats(m, v, c):
    o = np.argsort(m, kind="mergesort"); m, v, c = m[o], v[o], c[o]
    ok = np.isfinite(v) & np.isfinite(c); m, v, c = m[ok], v[ok], c[ok]
    ito = int(np.argmin(np.where(v < np.max(v) - 0.5, c, np.inf)))
    ms = np.arange(ito, -1, -1); post = np.arange(ito, len(v))
    r = {"TO_c": c[ito], "TO_v": v[ito], "n": len(v)}
    for d in (0.05, 0.10):
        r[f"S{int(d*100):02d}"] = cross(v, c, post, c[ito] + d); r[f"M{int(d*100):02d}"] = cross(v, c, ms, c[ito] + d)
    r["gap"] = r["S10"] - r["TO_v"]; r["dV05"] = r["S05"] - r["M05"]; r["dV10"] = r["S10"] - r["M10"]
    # A6's non-interpolated SGB point, for comparison
    isg = post[np.argmax(c[post] >= c[ito] + 0.10)]; r["gap_A6"] = v[isg] - v[ito]
    # number of points within 0.10 mag colour of the TO on the post-TO branch (sampling)
    r["npost"] = int(np.sum(c[post] < c[ito] + 0.10))
    return r

def wiso(run, age):
    p = f"{G}/iso_{key}/{run}/isos/isochrones_example.txt"
    if not os.path.exists(p): return None
    d = w_block(p, age)
    if d.ndim < 2 or len(d) < 1500: return None
    mm = BC.absolute(pd.DataFrame({"log_L": d[:, 2], "log_Teff": d[:, 3], "log_g": d[:, 4]}))
    return feats(d[:, 1], np.asarray(mm["F606W"]), np.asarray(mm["F606W"] - mm["F814W"]))

def d4(run):
    p = dpath.format(run)
    if not os.path.exists(p): return None
    df = pd.read_csv(p, sep=r"\s+", comment="#", header=None, names=ISO_COLUMNS, usecols=[1, 2, 7, 10, 12])
    out = {}
    for a in ages:
        b = df[np.isclose(df.isochrone_age_yr, a * 1e9, rtol=1e-6)]
        if not len(b): return None
        mm = BC.absolute(b); out[a] = feats(b.initial_mass.values, np.asarray(mm["F606W"]), np.asarray(mm["F606W"] - mm["F814W"]))
    return out

def ying(run, age):
    if h5 is None: return None
    g = h5[str(run)]["isochrones"]["cmd"]; k = str(int(round(age * 1000)))
    if k not in g: return None
    it = [x.decode() for x in g[k]["block0_items"][:]]; a = g[k]["block0_values"][:]
    return feats(a[:, it.index("Mass")], a[:, it.index("F606W")], a[:, it.index("F814W")])

runs = [int(x) for x in open(f"{G}/runs_{key}.txt").read().split()]
if cl == "M15": runs = [r for r in runs if r <= 10499]
rows = []
for r in runs:
    if len(rows) >= nr: break
    var = [float(l.split()[0]) for l in open(varp + str(r)) if l.strip()]
    if var[6] not in (0, 5): continue
    D = d4(r)
    if D is None: continue
    rec = {"run": r, "feh": var[0], "kttau": var[6], "opalcoef2": var[17], "cocoef": var[20]}
    good = True
    for a in ages:
        w = wiso(r, a)
        if w is None: good = False; break
        rec.update({f"W{a}_{k}": v for k, v in w.items()}); rec.update({f"D{a}_{k}": v for k, v in D[a].items()})
        y = ying(r, a)
        if y: rec.update({f"Y{a}_{k}": v for k, v in y.items()})
    if good: rows.append(rec)
R = pd.DataFrame(rows); R.to_csv(f"gapcheck_{cl}.csv", index=False)
def q(x):
    x = 1000 * np.asarray(x.dropna()); return f"{np.median(x):+6.1f} ({np.percentile(x,16):+.0f}..{np.percentile(x,84):+.0f}) n={len(x)}"
print(f"{cl}: {len(R)} KTTAU 0/5 runs, ages {ages}; mmag, median (16..84)")
a0 = ages[1]
for k in ("TO_c", "TO_v", "S10", "gap", "gap_A6", "dV05", "dV10", "M05"):
    print(f"  W - D4  {k:7s} @{a0}: {q(R[f'W{a0}_{k}'] - R[f'D{a0}_{k}'])}")
    if f"Y{a0}_{k}" in R:
        hi = R.cocoef >= 1
        print(f"  W - Y   {k:7s} @{a0} (cocoef>=1): {q(R.loc[hi, f'W{a0}_{k}'] - R.loc[hi, f'Y{a0}_{k}'])}")
        print(f"  Y - D4  {k:7s} @{a0} (cocoef>=1): {q(R.loc[hi, f'Y{a0}_{k}'] - R.loc[hi, f'D{a0}_{k}'])}")
print("  age derivatives (mmag/Gyr, median over runs, (late-early)/2 Gyr):")
for L in ("W", "D", "Y"):
    if f"{L}{ages[0]}_gap" not in R: continue
    for k in ("TO_v", "gap", "dV05", "dV10", "TO_c"):
        print(f"    {L} d{k}/dt: {q((R[f'{L}{ages[2]}_{k}'] - R[f'{L}{ages[0]}_{k}']) / (ages[2]-ages[0]))}")
from scipy.stats import spearmanr
for k in ("gap", "dV05", "TO_c"):
    d = R[f"W{a0}_{k}"] - R[f"D{a0}_{k}"]
    print(f"  Spearman(W-D4 {k}, opalcoef2) = {spearmanr(d, R.opalcoef2, nan_policy='omit')[0]:+.2f}; "
          f"linear fit at opalcoef2=1: {1000*np.polyval(np.polyfit(R.opalcoef2[d.notna()], d.dropna(), 1), 1.0):+.1f} mmag")
print(f"  sampling: W npost median {R[f'W{a0}_npost'].median()}, D4 {R[f'D{a0}_npost'].median()}" +
      (f", Ying {R[f'Y{a0}_npost'].median()}" if f'Y{a0}_npost' in R else ""))
