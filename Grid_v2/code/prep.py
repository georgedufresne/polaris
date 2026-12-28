#!/usr/bin/env python3
"""Grid_v2 prep (2026-12-28; user: "in /dartfs-hpc/scratch/f007058/Grid_v2 is a new grid, let's run it with mc mode dsep4").

Reads design_2p19.h5 (524,288 Sobol rows, one DSEP4 track each) and writes env/design.npy (memory-mapped by mkvar.py) and
env/columns.json. Checks before anything runs:
  - X + Y + Z = 1 and Z/X = ZX in every row; Z/X equal to the upstream DSEP4 gs98getz (Z/X convention, solar 0.02294)
    on a random sample (the run passes the design's Z and X to DSEP as RSCLZ/RSCLX, so this is the composition used);
  - mc_num = 2^23 + row (so a row is named by its mc_num);
  - every [alpha/Fe] has a Monte Carlo namelist in env/nml with LMonteCarlo=.TRUE.;
  - every value DSEP4's mread rejects when negative is non-negative (cocoef may be negative: LBlouin20 is on, |cocoef| <= 1).
"""
import json
import os
import subprocess
import sys

import h5py
import numpy as np

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
f = h5py.File(f"{G}/design_2p19.h5", "r")
cols = [c.decode() for c in f["columns"][()]]
d = f["data"][()]
C = {c: d[:, i] for i, c in enumerate(cols)}
n = len(d)
bad = []

X, Y, Z, ZX = C["X"], C["He Abundance"], C["Z"], C["ZX"]
if np.abs(X + Y + Z - 1).max() > 1e-12: bad.append("X+Y+Z != 1")
if np.abs(Z / X / ZX - 1).max() > 1e-12: bad.append("Z/X != ZX")
rng = np.random.default_rng(20261228)
rel = []
for i in rng.choice(n, 200, replace=False):
    zx = float(subprocess.run([f"{G}/env/bin/gs98getz", f"{C['FeH'][i]:.12f}", f"{C['AlphaFe'][i]:.1f}"],
                              capture_output=True, text=True).stdout.split()[0])
    rel.append(abs(zx - ZX[i]) / max(ZX[i], 1e-5))   # gs98getz prints 9 decimals: compare at that resolution
print(f"gs98getz (upstream, Z/X) vs design ZX on 200 random rows: max rel diff {max(rel):.2e}")
if max(rel) > 1e-4: bad.append("ZX differs from gs98getz")
mc = C["mc_num"]
if not np.array_equal(mc, 2 ** 23 + np.arange(n)): bad.append("mc_num != 2^23 + row")
for a in np.unique(C["AlphaFe"]):
    tag = {-0.2: "afem2", 0.0: "", 0.2: "afep2", 0.4: "afep4", 0.6: "afep6", 0.8: "afep8"}[round(float(a), 1)]
    nml = f"{G}/env/nml/gs98{tag}_3_DATA.nml"
    if "LMonteCarlo=.TRUE." not in open(nml).read(): bad.append(f"LMonteCarlo not on in {nml}")
for c in ("He Abundance", "Mixing Length", "He Diffusion", "Heavy Element Diffusion", "Surface Boundary Condition",
          "Envelope Overshooting", "Core Overshooting", "PP", "He3+He3", "He3+He4", "P+C12", "P+C13", "P+N14", "P+O16",
          "Low Temp Opacity", "High Temp Opacity", "Triple-Alpha", "Plasma Neutrino Loss", "C12+He4", "mass"):
    if (C[c] < 0).any(): bad.append(f"negative {c}")
if np.abs(C["Conductive Opacity"]).max() > 1: bad.append("|cocoef| > 1")
for p in ("physics", ):
    pass
phys = "".join(open(f"{G}/env/nml/{x}").read() for x in ("phys1.low.nml", "phys1medm.nml", "physhighm.nml"))
for sw in ("LBlouin20=.TRUE.", "LHS16=.TRUE.", "LdeBoer17=.TRUE."):
    if phys.count(sw) != 3: bad.append(f"{sw} not in all three physics namelists")
if bad:
    print("PREP FAILED:", bad); sys.exit(1)
np.save(f"{G}/env/design.npy", d)
json.dump(cols, open(f"{G}/env/columns.json", "w"))
print(f"OK: {n} rows, {len(cols)} columns -> env/design.npy, env/columns.json")
print(f"Z > 0.1 (beyond the OPAL tables' Z = 0.1): {int((Z > 0.1).sum())} rows; ALPHAE < 0.01 (envelope overshoot off in "
      f"mread): {int((C['Envelope Overshooting'] < 0.01).sum())}; ALPHAC < 0.005 (core overshoot off): "
      f"{int((C['Core Overshooting'] < 0.005).sum())}")
