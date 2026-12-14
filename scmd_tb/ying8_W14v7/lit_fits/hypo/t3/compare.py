#!/usr/bin/env python3
"""T3: isochrone construction vs tracks vs BCs, M15, same var sets (cocoef >= 1, KTTAU 0/5), features of
hypo/code/feat.py (= lit_fits/why/same_physics.py), absolute F606W and F606W-F814W.

  A    our DSEP4 MC tracks -> our pyeep isochrones (M15/iso_dsep4mc, the m15_final_mc 'iso'), MIST fehm225 BCs
  B1   our DSEP4 MC tracks -> Ying's isochrone code iso2.f (t3/out/iso2.<run>), its PHOENIX colours
  B2   the same iso2 isochrones, (log L, log Teff, log g) through MIST fehm225
  C1   Ying's tracks -> his isochrones (Zenodo M15_MC_iso.h5 cmd; = Catherine/M15/outiso/feh227cmd.<run>), PHOENIX
  C2   his theoretical isochrones (Catherine/M15/outiso/feh227.<run>: log L, log Teff, log g) through MIST fehm225
Differences: isochrone code = B2 - A; tracks/build (his 2024 build vs our DSEP4, same iso code and BCs) = C2 - B2;
BCs = C1 - C2 (his) and B1 - B2 (ours); total = C1 - A, reported as A - C1 ("ours - Ying") like WHY.md 2c.
Note: his theoretical files and the iso2 output start at ~0.66 Msun (lower MS cut), so the MS colour feature
(TO+0.6..2.4 mag) is evaluated only where both reach (TO+0.6..1.4 here, ms_c_short). -> t3/compare.txt, compare.csv"""
import sys

import h5py
import numpy as np
import pandas as pd

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from feat import BCTable, feats, mags, y_block                                           # noqa: E402

S = "/dartfs-hpc/scratch/f007058"
BC = BCTable(f"{S}/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")
RUNS = [int(x) for x in sys.argv[1:]] or [10010, 10027, 10011]
AGES = (12.0, 13.0, 14.0, 15.0, 16.0)


def theo_blocks(path):
    """iso2-format file -> {age_Myr: array(mass, logL, logTeff, logg, F606W, colour)}"""
    out, lines, i = {}, open(path).read().split("\n"), 0
    while i < len(lines):
        if lines[i].startswith("#NPTS"):
            h = lines[i + 1].lstrip("#").split()
            n, age = int(h[0]), float(h[3].rstrip("."))
            rows = []
            for r in lines[i + 3:i + 3 + n]:
                p = r.split()
                rows.append([float(p[1]), float(p[4]), float(p[3]), float(p[2]), float(p[-2]), float(p[-1])])
            out[round(age)] = np.array(rows)
            i += 3 + n
        else:
            i += 1
    return out


def mist(blk):
    d = np.column_stack([blk[:, 0], blk[:, 1], blk[:, 2], blk[:, 3]])        # mass, logL, logTeff, logg
    return mags(d, BC)


def ms_short(mass, m606, col):
    o = np.argsort(mass); mass, m, c = mass[o], m606[o], col[o]
    tip = int(np.argmin(m)); mass, m, c = mass[:tip + 1], m[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(mass < 1.2, c, 9)))
    s = (m > m[i] + 0.4) & (m < m[i] + 1.6); oo = np.argsort(m[s])
    return float(np.mean(np.interp(np.linspace(m[i] + 0.6, m[i] + 1.4, 20), m[s][oo], c[s][oo])))


def f_all(mass, m606, col):
    f = feats(mass, m606, col)
    f["ms_c_short"] = ms_short(mass, m606, col)
    return f


h5 = h5py.File(f"{S}/M15/zenodo_ying2025/M15_MC_iso.h5", "r")
rec = []
for r in RUNS:
    d = np.loadtxt(f"{S}/M15/iso_dsep4mc/{r}/isos/isochrones_example.txt", comments="#", usecols=(1, 2, 7, 10, 12))
    B = theo_blocks(f"{H}/t3/out/iso2.{r}")
    C = theo_blocks(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{r}")
    for age in AGES:
        a = round(age * 1000)
        blkA = d[np.abs(d[:, 0] - age * 1e9) < 1e3][:, 1:]
        F = {}
        try:
            F["A"] = f_all(*mags(blkA, BC))
            F["B1"] = f_all(B[a][:, 0], B[a][:, 4], B[a][:, 5])
            F["B2"] = f_all(*mist(B[a]))
            F["C1"] = f_all(*y_block(h5, r, age))
            F["C1theo"] = f_all(C[a][:, 0], C[a][:, 4], C[a][:, 5])      # his own PHOENIX columns of the theory file
            F["C2"] = f_all(*mist(C[a]))
        except Exception as ex:
            print(r, age, "skip", ex)
            continue
        for k, v in F.items():
            rec.append(dict(run=r, age=age, iso=k, **v))
df = pd.DataFrame(rec)
df.to_csv(f"{H}/t3/compare.csv", index=False)
K = [("to_c", "TO colour"), ("to_m", "TO F606W"), ("sgb_m", "SGB F606W"), ("gap", "TO-SGB gap"),
     ("ms_c_short", "MS colour TO+0.6..1.4"), ("rgb2.5_rel", "RGB(2.5)-TO colour"), ("rgb1.5_rel", "RGB(1.5)-TO colour")]
P = df.pivot_table(index=["run", "age"], columns="iso", values=[k for k, _ in K])
L = [f"T3 M15 runs {RUNS}: median over runs (min..max); A = our tracks + pyeep + MIST, B = our tracks + Ying's iso2 "
     "(B1 PHOENIX, B2 MIST), C = Ying's tracks + his code (C1 PHOENIX = Zenodo, C2 MIST on his L/Teff/g)"]
for age in AGES:
    if age not in P.index.get_level_values(1):
        continue
    x = P.xs(age, level="age")
    L.append(f"\n{age:.0f} Gyr ({len(x)} runs)")
    L.append(f"  {'feature':22s} {'iso code B2-A':>16s} {'tracks C2-B2':>16s} {'BC his C1-C2':>16s} {'BC ours B1-B2':>16s} "
             f"{'total A-C1 (ours-Ying)':>24s} {'C1theo-C1':>10s}")
    for k, lab in K:
        def s(v):
            v = v.dropna()
            return f"{v.median():+.4f} ({v.min():+.3f}..{v.max():+.3f})" if len(v) else "-"
        L.append(f"  {lab:22s} {s(x[(k, 'B2')] - x[(k, 'A')]):>16s} {s(x[(k, 'C2')] - x[(k, 'B2')]):>16s} "
                 f"{s(x[(k, 'C1')] - x[(k, 'C2')]):>16s} {s(x[(k, 'B1')] - x[(k, 'B2')]):>16s} "
                 f"{s(x[(k, 'A')] - x[(k, 'C1')]):>24s} {(x[(k, 'C1theo')] - x[(k, 'C1')]).median():+.4f}")
L.append("\nPer-Gyr change 12->14 of RGB(2.5)-TO colour: " + "; ".join(
    f"{k} {((P.xs(14.0, level='age')[('rgb2.5_rel', k)] - P.xs(12.0, level='age')[('rgb2.5_rel', k)]) / 2).median():+.4f}"
    for k in ("A", "B2", "C2", "C1")))
open(f"{H}/t3/compare.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
