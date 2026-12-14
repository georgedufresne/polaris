#!/usr/bin/env python3
"""T5: MIST ACS/WFC BC tables (F606W, F814W; Av = 0, Rv = 3.1) at the alpha-enhanced total metallicity of each run,
[M/H] = [Fe/H] + log10(0.638 f + 0.362), f = 10^[alpha/Fe] (Salaris, Chieffi & Straniero 1993 form), rounded to 0.01 dex,
linearly interpolated in [Fe/H] between the two bracketing MIST nodes (the raw MIST files contain BCs at scaled-solar
[Fe/H] only, so the [M/H] proxy is the standard way to stand in for alpha enhancement). Same npz layout and same
(Teff, log g) points as inputs/bc/make_bc.py (whose node tables this reproduces exactly at a node: checked below).
Writes t5/bc/bc_mist_acs_wfc_mh<+x.xx>.npz for every [M/H] of the sampled runs of the T5 fits, and t5/mh_runs.csv."""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/bc")
import make_bc                                                                       # noqa: E402

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from hypo_rescore import FITS, TESTS, mh_of, read_var                               # noqa: E402

NODES = {-3.0: "fehm300", -2.75: "fehm275", -2.5: "fehm250", -2.25: "fehm225", -2.0: "fehm200", -1.75: "fehm175",
         -1.5: "fehm150", -1.25: "fehm125", -1.0: "fehm100", -0.75: "fehm075"}
cache = {}


def node(x):
    if x not in cache:
        cache[x] = make_bc.build(NODES[x])
    return cache[x]


def table(mh):
    ks = sorted(NODES)
    lo = max(k for k in ks if k <= mh + 1e-9)
    hi = min(k for k in ks if k >= mh - 1e-9)
    a, b = node(lo), node(hi)
    assert np.array_equal(a["points"], b["points"]), "MIST nodes on different (Teff, log g) points"
    w = 0.0 if hi == lo else (mh - lo) / (hi - lo)
    out = dict(a)
    out["bc"] = (1 - w) * a["bc"] + w * b["bc"]
    out["feh"] = np.float64(mh)
    return out, lo, hi, w


rec = []
for fit in TESTS["T5"]:
    runs = [int(x) for x in open(f"{H}/runs/T5/{fit}/runs.txt").read().split()]
    setup = json.load(open(f"{H}/runs/T5/{fit}/setup.json"))
    for r in runs:
        v = read_var(FITS[fit]["var"].format(run=r))
        rec.append(dict(fit=fit, run=r, feh=v["FeH"], afe=v["alphafe"], mh=round(mh_of(v["FeH"], v["alphafe"]), 2),
                        node_table=os.path.basename(setup["bc"])))
df = pd.DataFrame(rec)
df.to_csv(f"{H}/t5/mh_runs.csv", index=False)
for mh in sorted(df.mh.unique()):
    p = f"{H}/t5/bc/bc_mist_acs_wfc_mh{mh:+.2f}.npz"
    if not os.path.exists(p):
        t, lo, hi, w = table(mh)
        np.savez(p, **t)
# check: a node reproduces inputs/bc exactly
ref = np.load("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/bc/bc_mist_acs_wfc_fehm200.npz")
t, *_ = table(-2.0)
print("node check fehm200:", np.array_equal(ref["points"], t["points"]), float(np.abs(ref["bc"] - t["bc"]).max()))
print(df.groupby("fit").agg(feh_med=("feh", "median"), afe_med=("afe", "median"), mh_med=("mh", "median"),
                            mh_min=("mh", "min"), mh_max=("mh", "max"), node=("node_table", "first")).to_string())
print("tables:", df.mh.nunique())
