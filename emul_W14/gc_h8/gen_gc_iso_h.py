#!/usr/bin/env python3
"""H v1.4 isochrones for the GC fits (2026-12-19; user: "let's try to do the M30 remake with emulator H as the
priority ... it's a flow matching model so you have to do draws per point ... at least 16 to 32 draws per point").

CONF1DENCE-H commit 0e083d6 (../CONF1DENCE-H_0e083d6): H v1.4, the DSEE v2 flow-matching emulator (H_v14.pt, 128 ODE
midpoint steps, calibrated draws), with the same inputs, format and age head v8 as W (age_head_v8.pt: md5 99520a5b,
identical in both packages).

ONE change against the W ext + v8 isochrones of ../gc_v8 (gen_gc_iso_v8.py): the stellar model that places each
backbone point.
  - backbone (EEP, mass): unchanged = gen_gc_iso_v8.py's invert() (production v1.4 recipe + jump guard + bottom-plateau
    drop), with W's age-head loader from CONF1DENCE-W 5fc61d1 on the CPU, so the masses are the W ext + v8 masses;
  - position (log Teff, log g, log L, log R, central He4, He-core mass): H, the per-output MEDIAN of N_DRAWS = 32 random
    draws per point (predict_H method="median": each draw integrates the ODE from a Gaussian x0), not the central
    (x0 = 0) prediction. Draws are seeded per (run, age): seed = run * 1000 + age index, so files are reproducible
    (bit-identical on the same GPU type; float noise across hardware, as W's flow across CPU types).
  - H runs on the GPU (--device cuda); the age head stays on the CPU.
    gen_gc_iso_h.py --cluster KEY --z-factor F --device cuda [--outdir DIR] RUN...   (gen_gc_iso.py arguments)"""
import importlib.util
import os
import sys

import numpy as np
import torch

S = "/dartfs-hpc/scratch/f007058/emul_W14"
HP = f"{S}/CONF1DENCE-H_0e083d6"
N_DRAWS = 32
_spec = importlib.util.spec_from_file_location("gen_gc_iso_v8", f"{S}/gc_v8/gen_gc_iso_v8.py")
v8 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(v8)        # loads W 5fc61d1 (age head v8) and gen_gc_iso with the guarded invert()
g = v8.g
sys.path.insert(0, HP)
_hs = importlib.util.spec_from_file_location("predict_H", f"{HP}/predict_H.py")
predict_H = importlib.util.module_from_spec(_hs)
_hs.loader.exec_module(predict_H)
WAgeHead = g.AgeHead
_state = {"run": None, "k": 0, "dev": "cpu"}


def _H(device="cpu"):
    _state["dev"] = device
    return predict_H.HEmulator(ckpt=f"{HP}/data/model/DSEE_H_v14/H_v14.pt", device=device)


def _age_head(device="cpu"):
    return WAgeHead(device="cpu")            # the W ext + v8 backbone: age head on the CPU whatever --device says


_phys_for = g.phys_for


def phys_for(run, *a, **k):
    _state["run"], _state["k"] = int(run), 0  # called once per run, before its ages: reset the per-run seed counter
    return _phys_for(run, *a, **k)


@torch.no_grad()
def median_draws(Hm, eep, mass, phys):
    seed = _state["run"] * 1000 + _state["k"]; _state["k"] += 1
    chunk = 1 << 19                          # samples per ODE batch; halved on a GPU out-of-memory (a smaller batch gives
    while True:                              # each point other, equally valid, draws: the CUDA stream depends on batch size)
        try:
            out = Hm.predict(np.asarray(eep, float), np.asarray(mass, float), phys=phys, method="median",
                             n_samples=N_DRAWS, seed=seed, chunk=chunk)
            break
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache(); chunk //= 2
            print(f"    out of memory: chunk -> {chunk}", flush=True)
            if chunk < 1 << 12:
                raise
    out.pop("EEP", None); out.pop("mass", None)
    # 2026-12-21: np.median is NaN when one of the 32 draws diverges (9 points in the 1000 M30 sets; fix_nan_rows.py).
    # Such points are redrawn and take the median over their finite draws.
    badp = ~np.all(np.isfinite(np.column_stack(list(out.values()))), axis=1)
    for j in np.nonzero(badp)[0]:
        raw = Hm.predict([float(eep[j])], [float(mass[j])], phys=phys, method="median", n_samples=N_DRAWS, raw=True, seed=seed + 500 + int(j))
        for k in out:
            out[k][j] = np.nanmedian(raw[k][0])
        print(f"    non-finite median at EEP {float(eep[j]):.2f}, mass {float(mass[j]):.5f}: redrawn, NaN-free median", flush=True)
    return out


g.WEmulator = _H
g.AgeHead = _age_head
g.phys_for = phys_for
g.central_mode = median_draws
for key, cfg in g.CLUSTERS.items():
    cfg["outdir"] = f"{S}/gc_h8/iso_{key}"
print(f"gen_gc_iso_h: H {HP}/data/model/DSEE_H_v14/H_v14.pt, median of {N_DRAWS} draws per point (seed run*1000 + age "
      f"index); backbone = gen_gc_iso_v8 (age head {v8.predict_W.MODELS['v14']['age']}, CPU); torch {torch.__version__}, "
      f"cuda available {torch.cuda.is_available()}" + (f" ({torch.cuda.get_device_name(0)})" if torch.cuda.is_available() else ""),
      flush=True)
if __name__ == "__main__":
    g.main()
