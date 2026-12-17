#!/usr/bin/env python3
"""Exact-replay check of the restored Python environment (2026-12-17; the scratch env was purged 2026-12-16 and restored
from the home conda env). Every grid cell is drawn from RandomState(crn_seed), so re-scoring a stored cell with the frozen
code must give the stored 2D KS. A difference means the restored environment changes results.
    smoke_replay.py FIT_DIR [N]
FIT_DIR: a refined fit dir (combined_2d_ks_results.csv) or a grid dir with units/*/*.ks.csv (an unfinished grid).
Samples N cells (default 4, seed 20261217) and prints stored vs replayed KS."""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

d = sys.argv[1].rstrip("/")
n = int(sys.argv[2]) if len(sys.argv) > 2 else 4
code = os.path.realpath(f"{d}/code")
sys.path.insert(0, code)
from isochronetoolbox.scmd import Setup, context      # noqa: E402

COLS = ["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"]
s = json.load(open(f"{d}/setup.json"))
ov = f"{d}/refine/setup_override.json"
if os.path.exists(ov):
    s.update(json.load(open(ov)))
S = Setup(**{k: v for k, v in s.items() if k in Setup.__dataclass_fields__})
if os.path.exists(f"{d}/combined_2d_ks_results.csv"):
    rows = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
else:
    fs = sorted(glob.glob(f"{d}/units/*/*.ks.csv"))[:40]
    rows = pd.concat([pd.read_csv(f, usecols=COLS) for f in fs], ignore_index=True)
pick = rows.sample(n, random_state=20261217)
ctx = context(S)
worst = 0.0
for _, r in pick.iterrows():
    age_yr, make = ctx.model(int(r.simulation_id), float(r.age_gyr))
    cat = make(np.random.RandomState(S.crn_seed), float(r.distance_modulus), float(r.extinction_ebv))
    ks = ctx.stage3(cat)["ks_statistic"]
    diff = ks - r.ks_statistic
    worst = max(worst, abs(diff))
    print(f"  run {int(r.simulation_id)} {r.age_gyr:5.1f} Gyr mu {r.distance_modulus:.3f} E {r.extinction_ebv:.4f}: "
          f"stored {r.ks_statistic:.10f} replayed {ks:.10f} diff {diff:+.2e}", flush=True)
print(f"{os.path.basename(d)} [{os.path.basename(S.bc)}]: max |diff| {worst:.2e} -> "
      f"{'EXACT' if worst < 1e-12 else ('OK (<1e-6)' if worst < 1e-6 else 'DIFFERENT')}")
