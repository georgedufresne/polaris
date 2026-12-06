#!/usr/bin/env python3
"""How strongly does W v1.4 (trained on Catherine's dsep3 Monte Carlo grid) respond to each of its 22 physics inputs?
A var-file column that was dead in the training physics should leave W's predictions unchanged (2026-12-06).

Each input is moved from mu - 1.5 sd to mu + 1.5 sd of the training labels (He abundance 0.245-0.26, [alpha/Fe] 0 -> 0.8,
KTTAU 0 -> 5), with everything else at the baseline. The deltas (high - low) are measured on:
  tams15    log age at the TAMS (EEP 454) of a 1.5 Msun star (convective core: core overshoot lengthens it)
  tams13_fe0  the same at 1.3 Msun and [Fe/H] = 0
  tams085   log age at the TAMS of a 0.85 Msun star (radiative core)
  ms08_T    log Teff at EEP 350 (mid main sequence) of 0.8 Msun
  rgb085_T  log Teff at EEP 800 (RGB) of 0.85 Msun
  tip085_L  log L at EEP 1055 (RGB tip) of 0.85 Msun
  tip085_Mc He-core mass at the tip of 0.85 Msun
Run with the home conda env (torch, zuko 1.2.0):
  ~/.conda/envs/fidanka-env/bin/python -I w_column_sensitivity.py > w_column_sensitivity.txt"""
import sys
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_fcfac3c_v7")
from predict_W import WEmulator, AgeHead  # noqa: E402

W, ah = WEmulator(), AgeHead()
names = ah.theta
base = dict(zip(names, ah.mu))
base.update({"FeH": -1.0, "He Abundance": 0.250, "AlphaFe": 0.4, "Surface Boundary Condition": 5.0})


def vec(over):
    p = dict(base); p.update(over)
    return np.array([p[n] for n in names])


def obs(p):
    r = {}
    r["tams15"] = ah.log_age(454.0, 1.5, p)[0]
    q = p.copy(); q[names.index("FeH")] = 0.0; q[names.index("He Abundance")] = 0.27
    r["tams13_fe0"] = ah.log_age(454.0, 1.3, q)[0]
    r["tams085"] = ah.log_age(454.0, 0.85, p)[0]
    r["ms08_T"] = W.predict(np.array([350.0]), np.array([0.8]), phys=list(p), method="central")["log_Teff"][0]
    o = W.predict(np.array([800.0, 1055.0]), np.array([0.85, 0.85]), phys=list(p), method="central")
    r["rgb085_T"], r["tip085_L"] = o["log_Teff"][0], o["log_L"][1]
    key = [k for k in o if "core" in k.lower() or "mhe" in k.lower() or "he_core" in k.lower()]
    r["tip085_Mc"] = o[key[0]][1] if key else np.nan
    return r


i = {n: k for k, n in enumerate(names)}
rng = {}
for n in names:
    k = i[n]
    lo, hi = ah.mu[k] - 1.5 * ah.sd[k], ah.mu[k] + 1.5 * ah.sd[k]
    if n == "He Abundance":
        lo, hi = 0.245, 0.260
    if n == "AlphaFe":
        lo, hi = 0.0, 0.8
    if n == "Surface Boundary Condition":
        lo, hi = 0.0, 5.0
    if n == "FeH":
        lo, hi = -1.3, -0.7
    rng[n] = (lo, hi)

cols = ["tams15", "tams13_fe0", "tams085", "ms08_T", "rgb085_T", "tip085_L", "tip085_Mc"]
print(f"baseline: {', '.join(f'{n}={base[n]:.4g}' for n in names)}")
print(f"{'input':28s} {'low':>8s} {'high':>8s} " + " ".join(f"{c:>11s}" for c in cols))
for n in names:
    lo, hi = rng[n]
    a, b = obs(vec({n: lo})), obs(vec({n: hi}))
    print(f"{n:28s} {lo:8.4f} {hi:8.4f} " + " ".join(f"{b[c] - a[c]:+11.5f}" for c in cols))
