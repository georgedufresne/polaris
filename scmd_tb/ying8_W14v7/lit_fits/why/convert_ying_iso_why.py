#!/usr/bin/env python3
"""Ying et al. (2025)'s own isochrones for one cluster (his Zenodo HDF5, scmd_tb/ying8_W14v7/zenodo/<cl>/), for the runs
of our W fit, in the DSEP block format our pipeline reads (model.read_dsep, iso_format "dsep"). Copy of
../../m15_yingiso_nozp/convert_ying_isochrones.py with the cluster as an argument: per age "#NPTS", "#<n> <mixlen>
<ALPHAC> <age Myr>.", a header, rows EEP, Mass, F606W, F606W-F814W (absolute, his values, full precision); 41 ages,
8-16 Gyr in 0.2. Age limits: the first age whose isochrone does not span absolute F606W < 1.0 to > 6.0, else 16.2.
Every file is read back with read_dsep and compared exactly with the HDF5 values.
    convert_ying_iso_why.py CLUSTER RUNS_FILE -> ying8_W14v7/lit_fits/why/iso_ying/<cl>/<run>/ying_cmd.<run>, age_limits_ying.json"""
import json
import os
import sys

import h5py
import numpy as np
import pandas as pd

E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import read_dsep   # noqa: E402

cl, runs_file = sys.argv[1], sys.argv[2]
assert cl != "NGC6362", "his NGC 6362 isochrones are one isochrone copied into every set"
OUT = f"{E}/lit_fits/why/iso_ying/{cl}"   # lit_fits copy (WHY diagnosis): only the runs rescored here
YF = h5py.File(f"{E}/zenodo/{cl}/{cl}_MC_iso.h5", "r")
runs = [int(x) for x in open(runs_file).read().split()]


def frame(g):
    return pd.DataFrame(g["block0_values"][()], columns=[x.decode() for x in g["block0_items"][()]])


lim, bad, nmax = {}, 0, 0.0
for run in runs:
    var = frame(YF[f"{run}/var"]).iloc[0]
    cmd = YF[f"{run}/isochrones/cmd"]
    ages = sorted(int(a) for a in cmd)
    blocks, ref, lim[run] = [], [], 16.2
    for a in ages:
        t = frame(cmd[str(a)]).sort_values("EEP")
        if lim[run] > 16.1 and not (t.F606W.min() < 1.0 and t.F606W.max() > 6.0):
            lim[run] = a / 1000
        n = len(t)
        body = "\n".join(f"{int(e)} {m!r} {v!r} {c!r}" for e, m, v, c in zip(t.EEP, t.Mass, t.F606W, t.F814W))
        blocks.append(f"#NPTS {n}\n#{n} {var.CMIXLA!r} {var.ALPHAC!r} {a}.\n# EEP Mass F606W F606W-F814W\n{body}")
        ref.append(pd.DataFrame({"isochrone_age_yr": a * 1e6, "initial_mass": t.Mass.values,
                                 "F606W": t.F606W.values, "F814W": t.F606W.values - t.F814W.values}))
    os.makedirs(f"{OUT}/{run}", exist_ok=True)
    path = f"{OUT}/{run}/ying_cmd.{run}"
    open(path, "w").write("\n".join(blocks) + "\n")
    back = read_dsep(path)
    ref = pd.concat(ref, ignore_index=True)
    ok = len(back) == len(ref) and all(np.array_equal(back[c].values, ref[c].values) for c in ref.columns)
    nmax = max(nmax, float(np.max(np.abs(back[ref.columns].values - ref.values))) if len(back) == len(ref) else np.inf)
    bad += not ok
json.dump({str(k): v for k, v in lim.items()}, open(f"{OUT}/age_limits_ying.json", "w"), indent=0)
v = np.array(list(lim.values()))
print(f"{cl}: {len(runs)} runs written to {OUT}; read back exactly: {len(runs) - bad} ({bad} not, max abs diff {nmax:g}); "
      f"ages per run {len(ages)} ({ages[0] / 1000}-{ages[-1] / 1000} Gyr); runs valid to 16 Gyr: {int((v > 16.1).sum())}; "
      f"others first fail at {sorted(set(v[v < 16.1]))[:10]}")
