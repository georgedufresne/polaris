#!/usr/bin/env python3
"""100 DSEP4 physics sets for an isochrone test set of the W emulator (2026-12-02), from a scrambled Sobol sequence.

One Sobol point per set in 23 dimensions (21 continuous inputs + [alpha/Fe] + surface boundary condition), scipy
qmc.Sobol(d=23, scramble=True, seed=SEED), 256 points; the first 100 whose metallicity is physical (Z <= ZMAX = 0.06,
from our gs98getz) are kept, in sequence order. Without the cap 8 of the first 100 points had Z = 0.05-0.14 (X down to
0.30), from [Fe/H] near +0.4 with [alpha/Fe] +0.6/+0.8: W's grid contains that corner, but it is beyond the OPAL tables
(Z <= 0.1) for the worst and far from any cluster we fit. Z = 0.06 still includes NGC 6791 (Z 0.033) and metal-rich
alpha-enhanced sets. Each coordinate u in [0, 1) is mapped to a physics value with the
distribution W's training grid used (ranges read from DSEE_labels.h5, the labels of the dsepX Monte Carlo grid):

  uniform over the training range:   mixing length 1.0-2.5, He diffusion (FGRY) and heavy-element diffusion (FGRZ)
                                     0.6-1.3, envelope and core overshoot 0-0.2, low-T opacity 0.7-1.3,
                                     conductive opacity -1..1 (Blouin20 perturbation), y_prim 0.244-0.249, dY/dZ 1.75-2.5
  [Fe/H]:                            uniform -2.5 to +0.45 (W's training spans -4 to +0.5; this test set covers the
                                     globular and open clusters we fit, M15/M92 -2.3 to NGC 6791 +0.3)
  normal, truncated at +/- 2 sigma:  the nuclear rates and opacity/neutrino multipliers, with the training means and
                                     widths: PP 0.9975 (0.0098), He3+He3 1.0292 (0.0971), He3+He4 1.0370 (0.0556),
                                     p+C12 0.9685 (0.3407), p+C13 1.4728 (0.2181), p+N14 0.4789 (0.0331),
                                     p+O16 1.1276 (0.0851), high-T opacity 1.0 (0.030), triple-alpha 1.0 (0.150),
                                     C12+He4 1.0 (0.150), plasma neutrinos 1.0 (0.050)
  discrete:                          [alpha/Fe] in {-0.2, 0, 0.2, 0.4, 0.6, 0.8} (the training values; DSEP4 has a
                                     namelist and opacities for each), KTTAU in {0, 5} (the only training values)

Initial helium Y = y_prim + dY/dZ * Z, with Z from the DSEP4 runner's gs98getz (ours) at the set's [Fe/H] and
[alpha/Fe]; line 2 of the var file is that Y (the runner sets X = 1 - Z - Y). W's grid computed Z with Martin's
gs98getz (1.121 x ours); compare with W by feeding it [Fe/H]_W = getz^-1(getz([Fe/H]) / 1.121), as ../gc_v7 does.

Writes var/var.<set> (DSEP4 22-line Monte Carlo format, the last line deboercoef = C12+He4), params.csv (one row per
set with the Sobol coordinates and every physics value) and logs/sobol_params.out (coverage per input).
    sobol_params.py"""
import os
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import norm, qmc

E = "/dartfs-hpc/scratch/f007058/emul_W14/testset_d4"
GETZ = "/dartfs-hpc/scratch/f007058/M15/dsep4/env/run/gs98getz"
SEED, N, FIRST, ZMAX = 20261202, 256, 30000, 0.06
U = {"FeH": (-2.5, 0.45), "y_prim": (0.244, 0.249), "dYdZ": (1.75, 2.5), "CMIXLA": (1.0, 2.5), "FGRY": (0.6, 1.3),
     "FGRZ": (0.6, 1.3), "ALPHAE": (0.0, 0.2), "ALPHAC": (0.0, 0.2), "alexcoef": (0.7, 1.3), "cocoef": (-1.0, 1.0)}
G = {"PP": (0.9975, 0.0098), "He3He3": (1.0292, 0.0971), "He3He4": (1.0370, 0.0556), "PC12": (0.9685, 0.3407),
     "PC13": (1.4728, 0.2181), "PN14": (0.4789, 0.0331), "PO16": (1.1276, 0.0851), "opalcoef2": (1.0, 0.030),
     "talphacoef": (1.0, 0.150), "deboercoef": (1.0, 0.150), "plascoef": (1.0, 0.050)}
AFE = [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8]
KT = [0, 5]
DIMS = list(U) + list(G) + ["alphafe", "KTTAU"]


def getz(feh, afe):
    return float(subprocess.run([GETZ, f"{feh:.6f}", f"{afe:.6f}"], capture_output=True, text=True).stdout)


def main():
    allpts = qmc.Sobol(d=len(DIMS), scramble=True, seed=SEED).random(N)
    lo, hi = norm.cdf(-2), norm.cdf(2)
    rows, kept, nrej = [], [], 0
    for j, u in enumerate(allpts):
        if len(rows) == 100:
            break
        p = {"set": FIRST + len(rows), "sobol_index": j}
        for i, name in enumerate(DIMS):
            x = u[i]
            p[f"u_{name}"] = x
            if name in U:
                a, b = U[name]
                p[name] = a + (b - a) * x
            elif name in G:
                m, s = G[name]
                p[name] = m + s * norm.ppf(lo + (hi - lo) * x)
            elif name == "alphafe":
                p[name] = AFE[min(int(x * len(AFE)), len(AFE) - 1)]
            else:
                p[name] = KT[min(int(x * len(KT)), len(KT) - 1)]
        p["Z"] = getz(p["FeH"], p["alphafe"])
        p["Y"] = p["y_prim"] + p["dYdZ"] * p["Z"]
        if p["Z"] > ZMAX:
            nrej += 1
            continue
        rows.append(p)
        kept.append(u)
    pts = np.array(kept)
    d = pd.DataFrame(rows)
    os.makedirs(f"{E}/var", exist_ok=True)
    for _, p in d.iterrows():
        lines = [(p.FeH, "FeH"), (p.Y, "He Abundance (initial Y = y_prim + dY/dZ Z)"), (p.alphafe, "alphafe"),
                 (p.CMIXLA, "CMIXLA"), (p.FGRY, "FGRY"), (p.FGRZ, "FGRZ"), (None, "KTTAU"), (p.ALPHAE, "ALPHAE"),
                 (p.ALPHAC, "ALPHAC"), (p.PP, "SSTANDARD(1) -- PP"), (p.He3He3, "SSTANDARD(2) -- He3+He3"),
                 (p.He3He4, "SSTANDARD(3) -- He3+He4"), (p.PC12, "SSTANDARD(4) -- P+C12"),
                 (p.PC13, "SSTANDARD(5) -- P+C13"), (p.PN14, "SSTANDARD(6) -- P+N14"), (p.PO16, "SSTANDARD(7) -- P+O16"),
                 (p.alexcoef, "alexcoef"), (p.opalcoef2, "opalcoef2"), (p.talphacoef, "talphacoef"),
                 (p.plascoef, "plascoef"), (p.cocoef, "cocoef (Blouin20 perturbation, LBlouin20 on)"),
                 (p.deboercoef, "deboercoef")]
        txt = "".join(f"{int(p.KTTAU):2d}            {lab}\n" if v is None else f"{v:9.6f}     {lab}\n" for v, lab in lines)
        open(f"{E}/var/var.{int(p.set)}", "w").write(txt)
    d.to_csv(f"{E}/params.csv", index=False)
    print(f"{len(d)} sets ({FIRST}-{FIRST + len(d) - 1}), Sobol d={len(DIMS)}, seed {SEED}; {nrej} points with Z > {ZMAX} "
          f"skipped (last Sobol index used {d.sobol_index.max()}); var files in {E}/var")
    print(f"{'input':12s} {'min':>9} {'max':>9} {'mean':>9}  fraction of the range covered by the sets' 10 deciles")
    for name in list(U) + list(G) + ["Y", "Z"]:
        x = d[name].values
        q = np.histogram(d[f"u_{name}"], bins=10, range=(0, 1))[0] if f"u_{name}" in d else None
        occ = "" if q is None else f"  {np.count_nonzero(q)}/10 deciles, counts {q.min()}-{q.max()}"
        print(f"{name:12s} {x.min():9.4f} {x.max():9.4f} {x.mean():9.4f}{occ}")
    print("alphafe:", d.alphafe.value_counts().sort_index().to_dict(), " KTTAU:", d.KTTAU.value_counts().to_dict())
    print(f"star discrepancy-type check, centred L2 discrepancy of the 100 points: {qmc.discrepancy(pts):.4f} "
          f"(100 iid uniform points, mean of 20 draws: "
          f"{np.mean([qmc.discrepancy(np.random.default_rng(i).random((100, len(DIMS)))) for i in range(20)]):.4f})")


if __name__ == "__main__":
    main()
