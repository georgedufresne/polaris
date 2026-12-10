#!/usr/bin/env python3
"""Independent check of F03: NGC 5053 Table 7 row vs Ying's 2D-KS and simple_iso files."""
import h5py, numpy as np, pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
def load(cl, f):
    d = pd.read_csv(f"{C}/{f}")
    n0 = len(d)
    d = d[np.isfinite(d.chi2)].copy()
    d["age"] = d.age / 1000.0
    h = h5py.File(f"{Z}/{cl}/{cl}_MC_iso.h5", "r")
    k0 = next(iter(h.keys())); names = [x.decode() for x in h[f"{k0}/var/block0_items"][()]]
    i = names.index("FeH")
    fm = {r: h[f"{r}/var/block0_values"][0, i] for r in d.mc_num.unique() if f"{r}" in h}
    d["FeH"] = d.mc_num.map(fm)
    return d, n0
def wstat(d, w):
    w = np.asarray(w, float); w = w / w.sum(); out = []
    for k in ("age", "FeH", "dm", "red"):
        m = np.nansum(w * d[k]); s = np.sqrt(np.nansum(w * (d[k] - m) ** 2)); out.append(f"{k} {m:.3f}+-{s:.3f}")
    return "  ".join(out) + f"  neff {1/np.sum(w**2):.0f}"
print("Published Table 7 NGC 5053 (main.tex l.483): 13.14 +- 0.54, -2.31 +- 0.11, 16.25 +- 0.04, 0.01 +- 0.01")
for fn, cut in (("NGC5053/utiles/NGC5053_chi2_2dKS.csv", True), ("NGC5053/utiles/NGC5053_chi2_simple_iso.csv", False)):
    d, n0 = load("NGC5053", fn)
    nbad = (d.chi2 >= 1).sum()
    if cut: d = d[d.chi2 < 1]
    best = d.chi2.min()
    print(f"\n== {fn}: rows {n0}, kept {len(d)} (chi2>=1 rows {nbad}), runs {d.mc_num.nunique()}, best {best:.5f}, "
          f"FeH missing {d.FeH.isna().sum()}, dm range {d.dm.min():.3f}-{d.dm.max():.3f}, red {d.red.min():.4f}-{d.red.max():.4f}")
    for s in (0.001, 0.002, 0.003, 0.004, 0.006, 0.01, 0.02):
        print(f"  Gauss s={s:<6}", wstat(d, np.exp(-0.5 * ((d.chi2 - best) / s) ** 2)))
    # windows in the statistic (any function of KS is a mixture of these)
    print("  KS windows (cells with best+a <= KS < best+a+0.002): mean age, FeH, dm")
    for a in np.arange(0, 0.03, 0.002):
        m = (d.chi2 >= best + a) & (d.chi2 < best + a + 0.002)
        if m.sum(): print(f"   +{a:.3f}: n {m.sum():6d}  age {d.age[m].mean():.2f}  FeH {d.FeH[m].mean():.3f}  dm {d.dm[m].mean():.3f}  red {d.red[m].mean():.4f}")
    if cut:
        # per-run reweighting: among near-best cells, what do low-dm cells look like
        m = d.chi2 < best + 0.006
        dd = d[m]
        print(f"  cells with KS < best+0.006: {m.sum()}; fraction dm<16.28: {(dd.dm<16.28).mean():.3f}; "
              f"those: age {dd.age[dd.dm<16.28].mean():.2f} FeH {dd.FeH[dd.dm<16.28].mean():.3f}")
        print("  best KS per age:", " ".join(f"{a:.1f}:{v:.4f}" for a, v in d.groupby('age').chi2.min().items() if abs(a-round(a))<1e-6))
        # best per run, then Gaussian on run-level
        r = d.loc[d.groupby("mc_num").chi2.idxmin()]
        print("  run-best only, Gauss 0.003:", wstat(r, np.exp(-0.5 * ((r.chi2 - best) / 0.003) ** 2)))
# controls: 2D-KS files of other clusters, simple_iso of others
PUB = {"M30": "12.57 +- 0.54, -2.20, 14.81, 0.03", "M55": "12.22 +- 0.56, -1.77, 14.03, 0.10",
       "NGC4147": "12.48 +- 0.54, -1.74, 16.48, 0.01", "NGC5466": "11.82 +- 0.73, -1.93, 16.14, 0.02",
       "NGC5053": "13.14 +- 0.54, -2.31, 16.25, 0.01"}
KS = {"M30": "M30/utile/M30_chi2_2dks.csv", "M55": "M55/utile/M55_2dks_chi2.csv", "NGC4147": "NGC4147/utile/NGC4147_chi2_vorbin.csv",
      "NGC5466": "NGC5466/utiles/NGC5466_chi2_2dKS.csv", "NGC5053": "NGC5053/utiles/NGC5053_chi2_2dKS.csv"}
SI = {"M30": "M30/utile/M30_chi2_simple_iso.csv", "M55": "M55/utile/M55_chi2_simple_iso.csv",
      "NGC5466": "NGC5466/utiles/NGC5466_chi2_simple_iso.csv", "NGC5053": "NGC5053/utiles/NGC5053_chi2_simple_iso.csv"}
print("\n== Gaussian s=0.003 on 2D-KS files (chi2<1) vs published")
for cl, f in KS.items():
    d, _ = load(cl, f); d = d[d.chi2 < 1]; b = d.chi2.min()
    print(f"  {cl:8s} best {b:.4f}  {wstat(d, np.exp(-0.5*((d.chi2-b)/0.003)**2))}  | pub {PUB[cl]}")
print("\n== Gaussian s=0.003 on simple_iso files vs published 2D-KS rows")
for cl, f in SI.items():
    d, _ = load(cl, f); b = d.chi2.min()
    print(f"  {cl:8s} best {b:.4f}  {wstat(d, np.exp(-0.5*((d.chi2-b)/0.003)**2))}  | pub {PUB[cl]}")
