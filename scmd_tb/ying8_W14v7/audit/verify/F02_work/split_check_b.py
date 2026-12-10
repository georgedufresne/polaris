"""F02 verify: cocoef split of Ying's own 2D-KS files, cocoef read from the Zenodo HDF5 var groups; s = 0.002/0.003/0.005."""
import numpy as np, pandas as pd, h5py
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"; Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
FILES = {"NGC4147": "NGC4147/utile/NGC4147_chi2_vorbin.csv", "NGC5053": "NGC5053/utiles/NGC5053_chi2_2dKS.csv",
         "NGC5466": "NGC5466/utiles/NGC5466_chi2_2dKS.csv", "M55": "M55/utile/M55_2dks_chi2.csv", "M30": "M30/utile/M30_chi2_2dks.csv"}
for cl, f in [(k, FILES[k]) for k in ("M55", "M30")]:
    d = pd.read_csv(f"{C}/{f}", usecols=["mc_num", "age", "chi2"]); d = d[d.chi2 < 1]; d["age"] /= 1000
    h = h5py.File(f"{Z}/{cl}/{cl}_MC_iso.h5", "r")
    it = [x.decode() for x in h[next(iter(h.keys()))]["var"]["block0_items"][:]]; ic = it.index("cocoef")
    co = {int(k): h[k]["var"]["block0_values"][0][ic] for k in h.keys()}
    d["cocoef"] = d.mc_num.map(co); best = d.chi2.min(); hi = d.cocoef >= 1
    out = [f"{cl}: {len(d)} cells, unmapped {d.cocoef.isna().sum()}, best KS >=1 {d[hi].chi2.min():.4f} / <1 {d[~hi].chi2.min():.4f}"]
    for s in (0.002, 0.003, 0.005):
        w = np.exp(-0.5 * ((d.chi2 - best) / s) ** 2); lo = d[~hi]; wl = np.exp(-0.5 * ((lo.chi2 - lo.chi2.min()) / s) ** 2)
        out.append(f"s={s}: w(>=1) {w[hi].sum()/w.sum():.4f}, age all {np.average(d.age, weights=w):.2f}, age <1 half {np.average(lo.age, weights=wl):.2f}")
    print("\n   ".join(out))
