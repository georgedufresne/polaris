#!/usr/bin/env python3
"""T7 analysis of t7/cells_<FIT>.csv.gz (t7_cells.py): which physics do the passing cells of each age pick, and which
inputs make a fixed-age fit better? -> t7/t7_<FIT>.txt
 A. per 1-Gyr age bin: passing (run, age) cells (z <= 3, the strict cut): count, runs, median [16-84] of the inputs and
    of mu0, E; the prior (all runs) for comparison
 B. at ages 12, 14, 16 (best per run): Spearman rank correlation of z with each input over all runs, and over the runs with
    z < 8 a linear regression of z on the standardised inputs (coef per prior sd, t)
 C. among passing cells: linear regression of age on the inputs (Gyr per prior sd) - the age-physics degeneracy the data
    allow; and age vs implied mu0"""
import sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
fit = sys.argv[1]
d = pd.read_csv(f"{H}/t7/cells_{fit}.csv.gz")
IN = ["CMIXLA", "FeH", "Yprim", "alphafe", "FGRY", "FGRZ", "alexcoef", "KTTAU", "ALPHAE"]
EX = ["mu0", "extinction_ebv", "distance_modulus"]
prior = d.drop_duplicates("simulation_id")
sd = {c: prior[c].std() for c in IN}
L = [f"T7 {fit}: {d.simulation_id.nunique()} runs, {len(d)} (run, age) best cells; prior sd: " +
     ", ".join(f"{c} {sd[c]:.3g}" for c in IN)]
q = lambda x: f"{np.median(x):+.3f} [{np.percentile(x, 16):+.3f} {np.percentile(x, 84):+.3f}]"
L.append("\nA. passing cells (z <= 3) per age bin: count / runs; median [16-84] of inputs, mu0, E")
L.append("   prior (all runs): " + "; ".join(f"{c} {q(prior[c])}" for c in IN[:6]))
for a0 in range(9, 17):
    s = d[(d.age_gyr >= a0) & (d.age_gyr < a0 + 1) & (d.z <= 3)]
    if len(s) == 0:
        L.append(f"   {a0}-{a0 + 1} Gyr: none"); continue
    L.append(f"   {a0}-{a0 + 1} Gyr: {len(s)} cells / {s.simulation_id.nunique()} runs; best z {d[(d.age_gyr >= a0) & (d.age_gyr < a0 + 1)].z.min():+.2f}; " +
             "; ".join(f"{c} {q(s[c])}" for c in IN[:6] + EX[:2]))
L.append("\nB. fixed age, best cell per run: Spearman(z, input) over all runs [p]; regression of z on standardised inputs over runs with z < 8 (coef per sd [t])")
for age in (12.0, 13.0, 14.0, 15.0, 16.0):
    x = d[(d.age_gyr - age).abs() < 1e-6]
    if len(x) < 30:
        continue
    sp = {c: spearmanr(x.z, x[c]) for c in IN}
    L.append(f"   {age:.0f} Gyr ({len(x)} runs, best z {x.z.min():+.2f}, passing {int((x.z <= 3).sum())}): Spearman " +
             ", ".join(f"{c} {sp[c][0]:+.2f}" for c in IN))
    y = x[x.z < 8]
    if len(y) > 40:
        A = np.column_stack([np.ones(len(y))] + [(y[c] - prior[c].mean()) / sd[c] for c in IN])
        b, *_ = np.linalg.lstsq(A, y.z.values, rcond=None)
        res = y.z.values - A @ b
        se = np.sqrt(np.diag(np.linalg.pinv(A.T @ A)) * (res @ res) / max(len(y) - A.shape[1], 1))
        L.append(f"      z<8 ({len(y)} runs) regression: " + ", ".join(f"{c} {b[k + 1]:+.2f} [{b[k + 1] / se[k + 1]:+.1f}]" for k, c in enumerate(IN)))
    top = x.nsmallest(20, "z")
    L.append("      20 best runs: " + "; ".join(f"{c} {np.median(top[c]):+.3f}" for c in IN[:6] + EX[:2]) +
             f"; their z {top.z.min():+.2f}..{top.z.max():+.2f}")
s = d[d.z <= 3]
L.append(f"\nC. passing cells ({len(s)} cells, {s.simulation_id.nunique()} runs): regression of age on standardised inputs (Gyr per prior sd [t])")
if len(s) > 30:
    A = np.column_stack([np.ones(len(s))] + [(s[c] - prior[c].mean()) / sd[c] for c in IN])
    b, *_ = np.linalg.lstsq(A, s.age_gyr.values, rcond=None)
    res = s.age_gyr.values - A @ b
    se = np.sqrt(np.diag(np.linalg.pinv(A.T @ A)) * (res @ res) / max(len(s) - A.shape[1], 1))
    L.append("   " + ", ".join(f"{c} {b[k + 1]:+.2f} [{b[k + 1] / se[k + 1]:+.1f}]" for k, c in enumerate(IN)) + f"; rms {np.sqrt(np.mean(res ** 2)):.2f} Gyr")
    for c in ("mu0", "extinction_ebv"):
        r = spearmanr(s.age_gyr, s[c])
        L.append(f"   age vs {c}: Spearman {r[0]:+.2f}; slope {np.polyfit(s[c], s.age_gyr, 1)[0]:+.2f} Gyr per unit")
open(f"{H}/t7/t7_{fit}.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
