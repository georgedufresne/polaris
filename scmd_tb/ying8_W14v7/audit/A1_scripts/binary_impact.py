#!/usr/bin/env python3
"""A1 audit (binary fractions): 2D-KS of fixed (run, age, mu, E) cells with different binary fractions.

Uses the fit's frozen code (<fit>/code) and its setup.json unchanged except binary_fraction.  Seed k uses
RandomState(crn_seed + k); k = 0 is the production draw, so the f_used / k = 0 row must reproduce the fit's KS
(checked against combined_2d_ks_results.csv).  W isochrones are read one age block at a time (fixed-width rows),
never whole.  Read-only: writes only the CSV named on the command line (inside audit/).

usage: binary_impact.py FITDIR 'CELLS_JSON' 'FBIN_JSON' NSEED OUT.csv
       CELLS_JSON = [[run, age, mu, E], ...]; FBIN_JSON = [0.0, 0.073, ...]
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd

FIT, CELLS, FBINS, NSEED, OUT = sys.argv[1], json.loads(sys.argv[2]), json.loads(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
sys.path.insert(0, os.path.join(FIT, "code"))
from isochronetoolbox.scmd import Setup, context                     # noqa: E402
from isochronetoolbox.scmd.model import ISO_COLUMNS                  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window                   # noqa: E402
from isochronetoolbox.scmd.stats import ks_2d                        # noqa: E402

S = Setup(**{k: v for k, v in json.load(open(os.path.join(FIT, "setup.json"))).items()
             if k in Setup.__dataclass_fields__})
t0 = time.time()
CTX = context(S)
print(f"context {time.time() - t0:.1f} s; n_obs(KS window) = {len(CTX.obs3)}; f_used = {S.binary_fraction}", flush=True)


def block(path, age):
    """One age block of a MIST-format fixed-width isochrone file, as a frame with ISO_COLUMNS."""
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"):
                break
            hdr += len(line)
        rl = len(line)
        n = (os.path.getsize(path) - hdr) // rl
        t = age * 1e9

        def age_at(i):
            fh.seek(hdr + i * rl)
            return float(fh.read(rl).split()[1])

        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)):
                    hi = mid
                else:
                    lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines())
    return pd.DataFrame(d, columns=ISO_COLUMNS[: d.shape[1]])


rows = []
for run, age, mu, e in CELLS:
    if S.iso_format == "mist" and os.path.getsize(S.iso.format(run=run)) > 60e6:   # big W files only; small files load whole
        blk = block(S.iso.format(run=run), age)
        CTX._iso = {run: blk}
    t1 = time.time()
    for fb in FBINS:
        object.__setattr__(CTX.s, "binary_fraction", float(fb))
        make = CTX.model(run, age)[1]
        for k in range(NSEED):
            cat = make(np.random.RandomState(S.crn_seed + k), mu, e)
            p = CTX.points(cat)
            ks = ks_2d(CTX.obs3, p[_window(p, S.ks_window)], CTX.obs3_cdf, S.ks_percentile)[0]
            rows.append((run, age, mu, e, fb, k, ks))
    print(f"cell {run} {age} {mu} {e}: {time.time() - t1:.1f} s", flush=True)
r = pd.DataFrame(rows, columns=["run", "age", "mu", "evi", "fbin", "seed", "ks"])
r.to_csv(OUT, index=False)
t = r.groupby(["run", "age", "mu", "evi", "fbin"]).ks.agg(["mean", "std"]).reset_index()
t0k = r[r.seed == 0].set_index(["run", "age", "mu", "evi", "fbin"]).ks.rename("ks_seed0")
print(t.join(t0k, on=["run", "age", "mu", "evi", "fbin"]).to_string(index=False, float_format=lambda v: f"{v:.5f}"))
