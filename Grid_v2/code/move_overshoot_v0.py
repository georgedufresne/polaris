#!/usr/bin/env python3
"""One-off (2026-12-28): set aside the rows run before the core-overshoot ramp (mkvar.py) so they are run again.
Moves status, tracks (m/iso_m/trk_m) and per-row logs to tests/overshoot_full_v0/<same layout>, for
  - every pilot row (0-511: no classic track file, careful probe, full design ALPHAC), and
  - every full-run row whose ALPHAC changes under the ramp (ALPHAC >= 0.005 and ramp < 1).
Rows whose ALPHAC is unchanged (ALPHAC < 0.005, or mass >= Mcrit + 0.2) keep their results. Then removes the claims of
rows without a status file, so the workers take them again (run only when no lgrid2 worker is in the queue)."""
import glob
import json
import os
import shutil
import subprocess

import numpy as np

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
T = f"{G}/tests/overshoot_full_v0"
q = subprocess.run(["squeue", "-u", "f007058", "-h", "-o", "%j"], capture_output=True, text=True).stdout.split()
assert not any(n.startswith("lgrid2_") and n != "lgrid2_rt1" for n in q), "lgrid2 workers still in the queue"
c = json.load(open(f"{G}/env/columns.json")); d = np.load(f"{G}/env/design.npy", mmap_mode="r")
C = {k: d[:, i] for i, k in enumerate(c)}
ZX_T = np.array([1.1e-5, 1.1e-4, 5.2e-4, 1.1e-3, 4.4e-3, 7.2e-3, 1.1e-2, 2.8e-2, 6.0e-2, 9.0e-2, 1.3e-1])
MC_T = ([2.1, 1.6, 1.4, 1.3, 1.2, 1.2, 1.2, 1.2, 1.1, 1.1, 1.0], [2.1, 1.6, 1.5, 1.4, 1.3, 1.2, 1.2, 1.2, 1.1, 1.1, 1.0],
        [1.9, 1.5, 1.3, 1.2, 1.2, 1.2, 1.2, 1.2, 1.0, 1.0, 0.9])
lz = np.log10(np.clip(C["ZX"], ZX_T[0], ZX_T[-1]))
col = np.array([np.interp(lz, np.log10(ZX_T), t) for t in MC_T])
a = np.clip(C["AlphaFe"], 0, 0.6)
mcrit = np.where(a <= 0.3, col[0] + (col[1] - col[0]) * a / 0.3, col[1] + (col[2] - col[1]) * (a - 0.3) / 0.3)
ramp = np.clip((C["mass"] - mcrit + 0.05) / 0.25, 0, 1)
changed = (C["Core Overshooting"] >= 0.005) & (ramp < 1)
nmov = nkeep = 0
for f in sorted(glob.glob(f"{G}/status/*/*.txt")):
    b = f.split("/")[-2]; r = int(os.path.basename(f)[:-4]); mc = 8388608 + r
    end = open(f).read().split()
    end = dict(x.split("=", 1) for x in end[1:] if "=" in x).get("end")
    if not (r < 512 or (changed[r] and end != "skipped_z")):
        nkeep += 1; continue
    for src in [f] + [f"{G}/tracks/{b}/{p}{mc}.gz" for p in ("m", "iso_m", "trk_m")] + glob.glob(f"{G}/logs/rows/{b}/{r}.*.log.gz"):
        if os.path.exists(src):
            dst = src.replace(G, T, 1); os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.move(src, dst)
    nmov += 1
nrel = 0
for cl in glob.glob(f"{G}/claims/*/*"):
    b, r = cl.split("/")[-2:]
    if not os.path.exists(f"{G}/status/{b}/{r}.txt"):
        shutil.rmtree(cl); nrel += 1
print(f"moved {nmov} rows to {T}; kept {nkeep}; released {nrel} claims")
