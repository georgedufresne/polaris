#!/usr/bin/env python3
"""Write the DSEP4 Monte Carlo var file (22-line format read by src/mread.f90) for one Grid_v2 design row, and print the
shell variables run_one.sh needs.   Usage: mkvar.py ROW VARFILE

Var lines (mread order) <- design column:
  FeH <- FeH; Y <- He Abundance; alphafe <- AlphaFe (written %.6f: subsrunmc.sh setupmix matches the string "0.400000");
  CMIXLA <- Mixing Length; FGRY <- He Diffusion; FGRZ <- Heavy Element Diffusion; KTTAU <- Surface Boundary Condition;
  ALPHAE <- Envelope Overshooting; ALPHAC <- Core Overshooting; SSTANDARD(1-7) <- PP, He3+He3, He3+He4, P+C12, P+C13,
  P+N14, P+O16; alexcoef <- Low Temp Opacity; opalcoef2 <- High Temp Opacity; talphacoef <- Triple-Alpha;
  plascoef <- Plasma Neutrino Loss; cocoef <- Conductive Opacity (Blouin20 perturbation, LBlouin20 on);
  deboercoef <- C12+He4.  (Same mapping as emul_W14/testset_d4/sobol_params.py.)
Core overshoot (2026-12-28): ALPHAC written = design ALPHAC x ramp(M, Mcrit), Mcrit = the critical mass for convective-core
overshoot of Demarque, Woo, Kim & Yi (2005, ApJS 155) as tabulated in DSEP4's own src/cco_param.f90 (call commented out
upstream, main.f90:214), interpolated linearly in log(Z/X) and in [alpha/Fe] (0.0/0.3/0.6 columns; -0.2 uses 0.0, 0.8 uses
0.6), with the table's Z/X = 5.2e-3 corrected to 5.2e-4 (its row label is X 0.7688, Z 0.0004). ramp = clip((M - Mcrit +
0.05)/0.25, 0, 1): 0 below Mcrit - 0.05, full at Mcrit + 0.2 (a linear version of cco_param's 0.05/0.10/0.15/0.20 staircase
over Mcrit..Mcrit+0.2). Why: with the full design ALPHAC on the tiny convective cores of 0.6-1.3 Msun stars, DSEP4 diverges
near core-H exhaustion (pilot: 0% failures at ALPHAC < 0.05, 39% at 0.10-0.15, 88% at 0.15-0.20); every earlier grid (W's
dsepX training, our M15/47 Tuc DSEP4 grids) had core overshoot off. mread switches overshoot off below ALPHAC 0.005.
mread uses FeH and Y only as header labels; the composition comes from RSCLZ/RSCLX, which run_one.sh sets to the design's
Z and X (Z/X from the upstream gs98getz at the row's own Y: X = (1-Y)/(1+Z/X), Z = X Z/X; Brian's convention).
"""
import json
import sys

import numpy as np

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
row, out = int(sys.argv[1]), sys.argv[2]
cols = json.load(open(f"{G}/env/columns.json"))
r = dict(zip(cols, np.load(f"{G}/env/design.npy", mmap_mode="r")[row]))
L = [("FeH", "FeH"), ("He Abundance", "He Abundance (initial Y)"), ("AlphaFe", "alphafe"), ("Mixing Length", "CMIXLA"),
     ("He Diffusion", "FGRY"), ("Heavy Element Diffusion", "FGRZ"), ("Surface Boundary Condition", "KTTAU"),
     ("Envelope Overshooting", "ALPHAE"), ("Core Overshooting", "ALPHAC"), ("PP", "SSTANDARD(1) -- PP"),
     ("He3+He3", "SSTANDARD(2) -- He3+He3"), ("He3+He4", "SSTANDARD(3) -- He3+He4"), ("P+C12", "SSTANDARD(4) -- P+C12"),
     ("P+C13", "SSTANDARD(5) -- P+C13"), ("P+N14", "SSTANDARD(6) -- P+N14"), ("P+O16", "SSTANDARD(7) -- P+O16"),
     ("Low Temp Opacity", "alexcoef"), ("High Temp Opacity", "opalcoef2"), ("Triple-Alpha", "talphacoef"),
     ("Plasma Neutrino Loss", "plascoef"), ("Conductive Opacity", "cocoef (Blouin20 perturbation, LBlouin20 on)"),
     ("C12+He4", "deboercoef")]
ZX_T = np.array([1.1e-5, 1.1e-4, 5.2e-4, 1.1e-3, 4.4e-3, 7.2e-3, 1.1e-2, 2.8e-2, 6.0e-2, 9.0e-2, 1.3e-1])
MC_T = ([2.1, 1.6, 1.4, 1.3, 1.2, 1.2, 1.2, 1.2, 1.1, 1.1, 1.0],    # [alpha/Fe] = 0.0
        [2.1, 1.6, 1.5, 1.4, 1.3, 1.2, 1.2, 1.2, 1.1, 1.1, 1.0],    # 0.3
        [1.9, 1.5, 1.3, 1.2, 1.2, 1.2, 1.2, 1.2, 1.0, 1.0, 0.9])    # 0.6
lz = np.log10(min(max(float(r["ZX"]), ZX_T[0]), ZX_T[-1]))
col = [np.interp(lz, np.log10(ZX_T), t) for t in MC_T]
a = min(max(float(r["AlphaFe"]), 0.0), 0.6)
mcrit = col[0] + (col[1] - col[0]) * a / 0.3 if a <= 0.3 else col[1] + (col[2] - col[1]) * (a - 0.3) / 0.3
ramp = min(max((float(r["mass"]) - mcrit + 0.05) / 0.25, 0.0), 1.0)
alphac_design = float(r["Core Overshooting"]); alphac_used = alphac_design * ramp
with open(out, "w") as fh:
    for c, lab in L:
        v = alphac_used if c == "Core Overshooting" else float(r[c])
        if c == "Surface Boundary Condition":
            fh.write(f"{int(round(v)):2d}            {lab}\n")
        elif c == "AlphaFe":
            fh.write(f"{v:9.6f}     {lab}\n")
        else:
            fh.write(f"{v:.10f}     {lab}\n")
m = float(r["mass"])
print(f"feh={float(r['FeH']):.10f} afe={float(r['AlphaFe']):.6f} yy={float(r['He Abundance']):.10f} "
      f"mixlen={float(r['Mixing Length']):.10f} zz={float(r['Z']):.10e} xx={float(r['X']):.10f} "
      f"sumass={m:.6f} mass={int(round(m * 1000))} mc={int(r['mc_num'])} "
      f"alphac_design={alphac_design:.6f} alphac_used={alphac_used:.6f} mcrit={mcrit:.4f}")
