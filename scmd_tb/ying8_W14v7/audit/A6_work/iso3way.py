"""A6: isochrone feature differences at fixed physics (same var set) and age: W v1.4 (+MIST, cluster node), our DSEP4 MC-on
(+MIST; M15 only) and Ying's own isochrones (his PHOENIX magnitudes; Zenodo HDF5). Features on the mass-sorted isochrone:
TO = bluest point brighter than M606_max - 0.5; MS colour at TO+1 and TO+2 mag; SGB = first post-TO point 0.10 mag redder
than the TO (its M606); RGB colour 1.5 mag above the SGB point. Differences are A - B, mmag; medians (16-84 %) over runs.
usage: iso3way.py CLUSTER AGE NRUNS"""
import os, sys, json
import numpy as np, pandas as pd, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable, ISO_COLUMNS
from trunc_weight import w_block
F = "/dartfs-hpc/scratch/f007058"; S = f"{F}/scmd_tb"; G = f"{F}/emul_W14/gc_v7"
CL = {"M15": ("m15w1000", f"{F}/M15/zenodo_ying2025/M15_MC_iso.h5", "fehm225", f"{G}/m15_1000/var/varfeh-227."),
      "NGC4147": ("ngc4147w1000", f"{S}/ying8_W14v7/zenodo/NGC4147/NGC4147_MC_iso.h5", "fehm175", f"{G}/ngc4147_1000/var/varfeh-182."),
      "NGC5053": ("ngc5053w1000", f"{S}/ying8_W14v7/zenodo/NGC5053/NGC5053_MC_iso.h5", "fehm225", f"{G}/ngc5053_1000/var/varfeh-225."),
      "NGC5466": ("ngc5466w1000", f"{S}/ying8_W14v7/zenodo/NGC5466/NGC5466_MC_iso.h5", "fehm200", f"{G}/ngc5466_1000/var/varfeh-200."),
      "M55": ("m55w1000", f"{S}/ying8_W14v7/zenodo/M55/M55_MC_iso.h5", "fehm200", f"{G}/m55_1000/var/varfeh-190."),
      "M30": ("m30w1000", f"{S}/ying8_W14v7/zenodo/M30/M30_MC_iso.h5", "fehm225", f"{G}/m30_1000/var/varfeh-231.")}
cl, age, nr = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
key, h5p, node, varp = CL[cl]
bcfile = f"{S}/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz" if node == "fehm225" else f"{S}/ying8_W14v7/inputs/bc/bc_mist_acs_wfc_{node}.npz"
BC = BCTable(bcfile)

def feats(m, v, c):
    o = np.argsort(m, kind="mergesort"); m, v, c = m[o], v[o], c[o]
    ok = np.isfinite(v) & np.isfinite(c); m, v, c = m[ok], v[ok], c[ok]
    ito = int(np.argmin(np.where(v < np.max(v) - 0.5, c, np.inf)))
    ms, post = np.arange(ito), np.arange(ito, len(v))
    r = {"TO_c": c[ito], "TO_v": v[ito]}
    for d in (1, 2):
        j = ms[np.argmin(abs(v[ms] - (v[ito] + d)))]; r[f"MS{d}_c"] = c[j]
    isg = post[np.argmax(c[post] >= c[ito] + 0.10)]; r["SGB_v"] = v[isg]
    j = post[np.argmin(abs(v[post] - (v[isg] - 1.5)))]; r["RGB_c"] = c[j]
    r["gap"] = r["SGB_v"] - r["TO_v"]
    return r

h5 = h5py.File(h5p, "r")
def ying(run):
    g = h5[str(run)]["isochrones"]["cmd"]; k = str(int(round(age * 1000)))
    if k not in g: return None
    it = [x.decode() for x in g[k]["block0_items"][:]]; a = g[k]["block0_values"][:]
    v = a[:, it.index("F606W")]; c = a[:, it.index("F814W")]
    return feats(a[:, it.index("Mass")], v, c)
def wiso(run):
    p = f"{G}/iso_{key}/{run}/isos/isochrones_example.txt"
    if not os.path.exists(p): return None
    d = w_block(p, age)
    if d.ndim < 2 or len(d) < 1500: return None      # skip broken blocks (F3)
    b = pd.DataFrame({"log_L": d[:, 2], "log_Teff": d[:, 3], "log_g": d[:, 4]}); mm = BC.absolute(b)
    return feats(d[:, 1], mm["F606W"], mm["F606W"] - mm["F814W"])
def d4(run):
    p = f"{F}/M15/iso_dsep4mc/{run}/isos/isochrones_example.txt"
    if cl != "M15" or not os.path.exists(p): return None
    df = pd.read_csv(p, sep=r"\s+", comment="#", header=None, names=ISO_COLUMNS, usecols=[1, 2, 7, 10, 12])
    b = df[np.isclose(df.isochrone_age_yr, age * 1e9, rtol=1e-6)]
    if not len(b): return None
    mm = BC.absolute(b); return feats(b.initial_mass.values, mm["F606W"], mm["F606W"] - mm["F814W"])

runs = [int(x) for x in open(f"{G}/runs_{key}.txt").read().split()]
if cl == "M15": runs = [r for r in runs if r <= 10499]
rows = []
for r in runs:
    if len(rows) >= nr: break
    var = [float(l.split()[0]) for l in open(varp + str(r)) if l.strip()]
    y, w = ying(r), wiso(r)
    if y is None or w is None: continue
    rec = {"run": r, "cocoef": var[20], "feh": var[0]}
    rec.update({f"Y_{k}": v for k, v in y.items()}); rec.update({f"W_{k}": v for k, v in w.items()})
    dd = d4(r)
    if dd: rec.update({f"D_{k}": v for k, v in dd.items()})
    rows.append(rec)
R = pd.DataFrame(rows); R.to_csv(f"iso3way_{cl}_{age}.csv", index=False)
def summ(a, b, sel, lab):
    out = []
    for k in ("TO_c", "TO_v", "MS1_c", "MS2_c", "SGB_v", "gap", "RGB_c"):
        x = 1000 * (R.loc[sel, f"{a}_{k}"] - R.loc[sel, f"{b}_{k}"]).dropna()
        if len(x): out.append(f"{k} {np.median(x):+.0f} ({np.percentile(x,16):+.0f}..{np.percentile(x,84):+.0f})")
    print(f"  {lab} [{sel.sum()} runs]: " + ", ".join(out))
print(f"{cl} {age} Gyr, {len(R)} runs (W node {node}); A-B in mmag, median (16..84%); gap = SGB_v - TO_v")
hi = R.cocoef >= 1
summ("W", "Y", hi, "W - Ying, cocoef>=1"); summ("W", "Y", ~hi, "W - Ying, cocoef<1")
if "D_TO_c" in R:
    summ("W", "D", R.D_TO_c.notna(), "W - DSEP4"); summ("Y", "D", R.D_TO_c.notna() & hi, "Ying - DSEP4, cocoef>=1")
