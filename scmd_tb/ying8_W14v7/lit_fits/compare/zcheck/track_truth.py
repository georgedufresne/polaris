#!/usr/bin/env python3
"""Ground truth without any isochrone code: real DSEP4 Monte Carlo tracks (5 M30 test sets; masses 0.64-0.80) read at a
fixed age give (mass, M606) exactly. Compare M606 at those masses with W's isochrone (as fitted, our Z) and Ying's
isochrone, linearly interpolated in mass exactly as the sCMD code does. Ying's colours (V&C at the set's composition)
for all. The star counts per CMD region are set by M606(mass), so the spacing M606(0.68) - M606(0.70) - M606(0.75) is
what matters.
    track_truth.py -> track_truth.txt"""
import gzip, os, sys
import h5py, numpy as np, pandas as pd
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block                     # noqa: E402
from hypo_rescore import read_var                                     # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__)); D4 = "/dartfs-hpc/scratch/f007058/ying8_d4mc"
MASSES = (0.64, 0.68, 0.70, 0.75)
runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()][:5]
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")


def track_at(path, age):
    rows = [l.split() for l in gzip.open(path, "rt") if l.strip() and not l.lstrip().startswith("#")]
    a = np.array([[float(x) for x in r[:5]] for r in rows if len(r) == 12 and r[0][0].isdigit()])
    if age * 1e9 > a[:, 0].max():
        return None
    k = np.searchsorted(a[:, 0], age * 1e9)
    f = (age * 1e9 - a[k - 1, 0]) / (a[k, 0] - a[k - 1, 0])
    lt, lg, ll = (a[k - 1, 1:4] + f * (a[k, 1:4] - a[k - 1, 1:4]))
    return ll, lt, lg


def iso_m606(mass, v, at):
    o = np.argsort(mass); m, V = mass[o], v[o]
    tip = int(np.argmin(V)); m, V = m[:tip + 1], V[:tip + 1]
    return np.interp(at, m, V)


rec = []
for r in runs:
    vv = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
    bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(vv['FeH'],2):+.2f}_afe{round(vv['alphafe'],2):+.2f}.npz")
    for age in (12.0, 14.0, 16.0):
        ym, yv, _ = y_block(h5, r, age)
        wm, wv, _ = mags(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{r}/isos/isochrones_example.txt", age), bc)
        row = dict(run=r, age=age)
        for M in MASSES:
            row[f"W_{M}"] = float(iso_m606(wm, np.asarray(wv), M)); row[f"Y_{M}"] = float(iso_m606(ym, yv, M))
            for var in ("t4alex15", "t4mz"):
                p = f"{D4}/M30_{var}/tracks/{r}/iso_m{int(round(M * 1000)):04d}.feh231.{r}.gz"
                t = track_at(p, age) if os.path.exists(p) else None
                if t is not None:
                    ll, lt, lg = t
                    mm, v6, _ = mags(np.array([[M, ll, lt, lg]]), bc)
                    row[f"{var}_{M}"] = float(np.asarray(v6)[0])
        rec.append(row)
d = pd.DataFrame(rec); d.to_csv(f"{Z}/track_truth.csv", index=False)
out = ["M606 at fixed mass and age (median over the 5 test sets); 'spacing' = M606(0.68)-M606(0.75) and M606(0.70)-M606(0.75): "
       "the magnitude range a fixed mass range covers, which sets the star counts"]
for age in (12.0, 14.0, 16.0):
    x = d[d.age == age]
    for lab, pre in (("real track, our Z, alexcoef 1.5", "t4alex15"), ("real track, Ying's Z", "t4mz"), ("W isochrone (our Z)", "W"),
                     ("Ying isochrone", "Y")):
        cols = [f"{pre}_{M}" for M in MASSES]
        if not all(c in x for c in cols) or x[cols].isna().all().any():
            continue
        med = x[cols].median()
        s1 = (x[cols[1]] - x[cols[3]]).median(); s2 = (x[cols[2]] - x[cols[3]]).median()
        out.append(f"{age:4.0f} Gyr {lab:32s}: " + " ".join(f"M{M}: {med[c]:.3f}" for M, c in zip(MASSES, cols))
                   + f" | spacing 0.68-0.75 {s1:.4f}, 0.70-0.75 {s2:.4f}")
    for a, b in (("W", "t4alex15"), ("Y", "t4mz"), ("W", "Y")):
        if all(f"{a}_{M}" in x and f"{b}_{M}" in x for M in MASSES):
            dd = [(x[f"{a}_{M}"] - x[f"{b}_{M}"]).median() for M in MASSES]
            out.append(f"        {a} - {b}: " + " ".join(f"M{M}: {v:+.4f}" for M, v in zip(MASSES, dd)))
txt = "\n".join(out); open(f"{Z}/track_truth.txt", "w").write(txt + "\n"); print(txt)
