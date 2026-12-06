#!/usr/bin/env python3
"""Which var-file column drives the W v7 - DSEP4 isochrone difference for M15? (2026-12-06)
For 100 runs of the 338-run M15 W fit at 13.5 Gyr: W - DSEP4 (Monte Carlo on) in F606W-F814W at the main sequence
(M606 5.5), turn-off colour, turn-off M606, subgiant branch (TO - 1 mag), and the SGB - MS span (what slides the fit along
the age-reddening valley); then the Spearman correlation of each with the 22 var-file values. Measurement code as in
colour_offsets.py. Candidates: opalcoef2 acts in DSEP4 (Chaboyer & Krauss scheme, opalcoef1 = 0.98(2 opalcoef2 - 1) below
log T 6.0) but was dead in W's training code; core overshoot is 0 in all M15 var files.
Output: logs/w_minus_d4_vs_physics.out"""
import json
import sys
import numpy as np
from scipy.stats import spearmanr
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
sys.path.insert(0, f"{B}/tuc_final_W14v7/code")
from isochronetoolbox.scmd.model import BCTable, read_isochrones, select_age    # noqa: E402

CL = sys.argv[1] if len(sys.argv) > 1 else "m15"   # m15 (13.5 Gyr) or 47tuc (12.0 Gyr), added 2026-12-06
WFIT, DFIT, AGE, VAR = {"m15": ("m15_final_W14v7", "m15_final_mc", 13.5, "/dartfs-hpc/scratch/f007058/M15/dsep4/var/varfeh-227.{r}"),
                        "47tuc": ("tuc_final_W14v7", "tuc_final_mc", 12.0, "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_d4v2_build/var/varfeh-077.{r}")}[CL]
sw, sd = json.load(open(f"{B}/{WFIT}/setup.json")), json.load(open(f"{B}/{DFIT}/setup.json"))
bc = BCTable(sw["bc"])
LAB = ["FeH", "Y", "alphafe", "CMIXLA", "FGRY", "FGRZ", "KTTAU", "ALPHAE", "ALPHAC", "PP", "He3He3", "He3He4", "PC12",
       "PC13", "PN14", "PO16", "alexcoef", "opalcoef2", "talphacoef", "plascoef", "cocoef", "deboercoef"]


def meas(path):
    _, rows = select_age(read_isochrones(path), AGE, exact=True)
    m = bc.absolute(rows)
    v, c = m["F606W"], m["F606W"] - m["F814W"]
    ok = np.isfinite(v) & np.isfinite(c); v, c = v[ok], c[ok]
    ito = int(np.argmin(c))
    ms = np.interp(-5.5, -v[:ito + 1], c[:ito + 1])
    up = np.arange(len(v)) > ito
    sgb = np.interp(-(v[ito] - 1.0), -v[up], c[up])
    return np.array([ms, c[ito], v[ito], sgb, sgb - ms])


runs = open(f"{B}/{WFIT}/runs.txt").read().split()[::3][:100]
D, P = [], []
for r in runs:
    try:
        D.append(meas(sw["iso"].format(run=r)) - meas(sd["iso"].format(run=r)))
    except Exception as e:      # noqa: BLE001
        print("skip", r, e); continue
    P.append([float(l.split()[0]) for l in open(VAR.format(r=r))][:22])
D, P = np.array(D), np.array(P)
names = ["MS(5.5) colour", "TO colour", "TO M606", "SGB colour", "SGB-MS span"]
print(f"{CL}: {len(D)} runs, {AGE} Gyr, W v7 - DSEP4 (mmag): median (16-84%)")
for k, n in enumerate(names):
    print(f"  {n:16s} {np.median(D[:, k]) * 1e3:+7.1f} ({np.percentile(D[:, k], 16) * 1e3:+.1f}..{np.percentile(D[:, k], 84) * 1e3:+.1f})")
print("\nSpearman rho of each offset with each var-file column (|rho| > 0.2 is about 2 sigma for 100 runs):")
print(f"{'column':12s} {'range':>17s} " + " ".join(f"{n[:12]:>13s}" for n in names))
for j, l in enumerate(LAB):
    x = P[:, j]
    if np.ptp(x) == 0:
        print(f"{l:12s} constant {x[0]:.4f}"); continue
    rs = [spearmanr(x, D[:, k])[0] for k in range(len(names))]
    print(f"{l:12s} {x.min():8.4f}-{x.max():8.4f} " + " ".join(f"{r:+13.2f}" for r in rs))

np.savez(f"logs/w_minus_d4_vs_physics_{CL}.npz", D=D, P=P, runs=np.array(runs[:len(D)]))
k = LAB.index("opalcoef2"); x = P[:, k]
print("\nlinear fit of W - DSEP4 against opalcoef2 (mmag): value at opalcoef2 = 0.955 / 1.000 / 1.045, slope per 0.03 (1 sigma)")
for j, n in enumerate(names):
    b, a = np.polyfit(x, D[:, j] * 1e3, 1)
    res = D[:, j] * 1e3 - (a + b * x)
    print(f"  {n:16s} {a + b * 0.955:+7.1f} / {a + b * 1.0:+7.1f} / {a + b * 1.045:+7.1f}   slope {b * 0.03:+6.1f} per 0.03   scatter after fit {res.std():.1f}")
