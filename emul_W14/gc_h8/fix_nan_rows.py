#!/usr/bin/env python3
"""Repair the rows where H's 32-draw median came out NaN (2026-12-21). The generator took np.median over the 32 draws,
which is NaN when a single draw diverges (an ODE integration from an extreme Gaussian x0). Found by the completeness
check (check_v8.py: object dtype) in 9 of the 1000 M30 sets, one row each. Each such row is recomputed on the CPU from 32
fresh draws (seed run * 1000 + 900 + row count), taking the per-output median over the finite draws (= what a NaN-aware
median gives); the number of non-finite draws is reported. Every other line of the file is kept byte for byte.
    fix_nan_rows.py RUN... (cluster m30w1000, z-factor 1.0)  -> fix_nan_rows.log"""
import importlib.util, os, sys
import numpy as np, torch
torch.set_num_threads(4)
spec = importlib.util.spec_from_file_location("gen_h", "/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/gen_gc_iso_h.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); g = m.g
H = m._H("cpu"); lh, default = H.fmt["label_header"], H.fmt["label_default"]
g.PREFIX = g.CLUSTERS["m30w1000"]["prefix"]
OUTS = {5: "he_core_mass", 7: "log_L", 10: "log_Teff", 11: "log_R", 12: "log_g", 22: "center_he4"}
log = []
for run in [int(r) for r in sys.argv[1:]]:
    f = f"/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/iso_m30w1000/{run}/isos/isochrones_example.txt"
    lines = open(f).read().splitlines(keepends=True)
    bad = [i for i, s in enumerate(lines) if not s.startswith("#") and s.strip() and "NAN" in s.upper()]
    phys = m.phys_for(run, g.CLUSTERS["m30w1000"]["vardir"], lh, default, "zero")
    phys[lh.index("FeH")] = g.feh_for_z(g.getz(phys[0], phys[2]) / 1.0, phys[2])
    for k, i in enumerate(bad):
        v = np.array(lines[i].split(), dtype=float)
        raw = H.predict([v[0]], [v[2]], phys=phys, method="median", n_samples=32, raw=True, seed=run * 1000 + 900 + k)
        nbad = int(sum(~np.isfinite(raw[n][0]).all() for n in OUTS.values()))
        nfin = int(np.isfinite(np.column_stack([raw[n][0] for n in OUTS.values()])).all(axis=1).sum())
        for col, n in OUTS.items():
            v[col] = np.nanmedian(raw[n][0])
        lines[i] = "".join(f"{x:28.16E}" for x in v) + "\n"
        log.append(f"{run} line {i + 1}: EEP {v[0]:.2f}, age {v[1] / 1e9:.1f} Gyr, mass {v[2]:.5f} -> {nfin}/32 finite fresh draws; "
                   f"log L {v[7]:.4f}, log Teff {v[10]:.4f}")
    tmp = f + ".tmp"; open(tmp, "w").writelines(lines); os.replace(tmp, f)
open("/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/fix_nan_rows.log", "a").write("\n".join(log) + "\n"); print("\n".join(log))
