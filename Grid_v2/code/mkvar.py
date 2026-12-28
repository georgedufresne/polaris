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
with open(out, "w") as fh:
    for c, lab in L:
        v = float(r[c])
        if c == "Surface Boundary Condition":
            fh.write(f"{int(round(v)):2d}            {lab}\n")
        elif c == "AlphaFe":
            fh.write(f"{v:9.6f}     {lab}\n")
        else:
            fh.write(f"{v:.10f}     {lab}\n")
m = float(r["mass"])
print(f"feh={float(r['FeH']):.10f} afe={float(r['AlphaFe']):.6f} yy={float(r['He Abundance']):.10f} "
      f"mixlen={float(r['Mixing Length']):.10f} zz={float(r['Z']):.10e} xx={float(r['X']):.10f} "
      f"sumass={m:.6f} mass={int(round(m * 1000))} mc={int(r['mc_num'])}")
