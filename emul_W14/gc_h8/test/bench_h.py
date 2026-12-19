#!/usr/bin/env python3
"""GPU benchmark of H v1.4 for the isochrone generation (2026-12-19; user: "find what gpus would run fast").
Workload = one M30 age block: 2150 (EEP, mass) points (EEP 229-1055 on the pyeep-1.4 spacing, masses 0.35-0.80),
M30-like physics; H's per-output median of 32 draws per point (what gen_gc_iso_h.py does), timed after a warm-up:
  - fp32 (the reference) at three batch sizes (chunk = samples per ODE batch: 2^17, 2^19, 2^21);
  - TF32 matmuls (Ampere and newer) at the best chunk, and its effect on the outputs vs fp32 (same seed);
  - the central prediction (x0 = 0), for reference.
Prints one summary line: GPU, s per age block, projected h per set (91 ages) and GPU-h per 1000 sets.
    bench_h.py      (on a GPU node)"""
import sys
import time

import numpy as np
import torch

HP = "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-H_0e083d6"
sys.path.insert(0, HP)
from predict_H import HEmulator  # noqa: E402

dev = "cuda"
name = torch.cuda.get_device_name(0)
mem = torch.cuda.get_device_properties(0).total_memory / 2**30
H = HEmulator(ckpt=f"{HP}/data/model/DSEE_H_v14/H_v14.pt", device=dev)
phys = list(H.fmt["label_default"]); phys[0], phys[1], phys[2] = -2.33, 0.248, 0.4
eep = np.concatenate([np.arange(229, 240, 0.05), np.arange(240, 1017, 0.5), np.arange(1017, 1055, 0.1)])[:2150]
mass = np.interp(eep, [229, 450, 1055], [0.35, 0.79, 0.80])
N = len(eep)


def run(method, chunk, n=32, seed=1):
    torch.cuda.synchronize(); t = time.time()
    o = H.predict(eep, mass, phys=phys, method=method, n_samples=n, seed=seed, chunk=chunk)
    torch.cuda.synchronize()
    return time.time() - t, o


torch.backends.cuda.matmul.allow_tf32 = False; torch.backends.cudnn.allow_tf32 = False
run("median", 1 << 17)                                  # warm-up
res = {}
for c in (1 << 17, 1 << 19, 1 << 21):
    try:
        res[c] = run("median", c)
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache(); print(f"chunk 2^{c.bit_length() - 1}: out of memory", flush=True)
for c, (t, _) in res.items():
    print(f"fp32 median-32, chunk 2^{c.bit_length() - 1}: {t:.2f} s per age block ({N} points)", flush=True)
cb = min(res, key=lambda c: res[c][0]); t32, o32 = res[cb]
tc, _ = run("central", 1 << 19)
print(f"fp32 central: {tc:.2f} s", flush=True)
torch.backends.cuda.matmul.allow_tf32 = True; torch.backends.cudnn.allow_tf32 = True
run("median", cb)
ttf, otf = run("median", cb)
d = {k: np.abs(otf[k] - o32[k]).max() * 1e3 for k in ("log_Teff", "log_L", "log_g")}
print(f"TF32 median-32, chunk 2^{cb.bit_length() - 1}: {ttf:.2f} s; max |TF32 - fp32| log Teff {d['log_Teff']:.4f}, "
      f"log L {d['log_L']:.4f}, log g {d['log_g']:.4f} mdex", flush=True)
print(f"SUMMARY | {name} ({mem:.0f} GB) | fp32 {t32:.2f} s/age -> {t32 * 91 / 3600:.2f} h/set, {t32 * 91 * 1000 / 3600:.0f} GPU-h/1000 sets "
      f"| TF32 {ttf:.2f} s/age -> {ttf * 91 / 3600:.2f} h/set (max diff log L {d['log_L']:.4f} mdex) | central fp32 {tc:.2f} s/age", flush=True)
