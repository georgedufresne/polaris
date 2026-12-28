#!/usr/bin/env python3
"""Bootstrap null of the 4M-star KS: n_obs fake observed stars against a ~4M-star model of the same cell.

    boot4m.py FITDIR OUT cell                -> OUT/boot/cell.json: the 4M fit's best lattice cell (lowest ks4_lat)
    boot4m.py FITDIR OUT worker TASK NTASKS N
    boot4m.py FITDIR OUT collect             -> OUT/bootstrap_4m.csv, OUT/bootstrap_4m_summary.json

Our bootstrap (isochronetoolbox.scmd.bootstrap, as the n_obs fit ran it: fresh_reference, resample_ast) with one change,
the size of the model side. Realisation i:
  data side  = a fresh sCMD of the cell from the grid's own generator with n_obs stars, full artificial-star set,
               RandomState(2,000,000 + i), cut to the KS window (exactly the n_obs bootstrap's reference);
  model side = a widened ~4M sCMD of the cell, RandomState(i), error model from the artificial-star resample
               1,000,000 + i (exactly the n_obs bootstrap's realisation, with ~4M stars instead of n_obs);
  KS         = the 4M fit's statistic at the cell (no shift).
This is Martin's null in kind (vorbin_chi2.py KS_2d_resample: n_obs stars drawn from a 100k sCMD against a 1M sCMD).
"""
import glob
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scmd4m as B  # noqa: E402

AST_SEED, REF_SEED = 1_000_000, 2_000_000


def cell(out):
    u = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(out, "units", "*.csv"))], ignore_index=True)
    b = u.loc[u.ks4_lat.idxmin()]
    c = {"simulation_id": int(b.run), "age_gyr": float(b.age), "distance_modulus": round(float(b.mu_lat), 4),
         "extinction_ebv": round(float(b.e_lat), 4), "ks4_lat": float(b.ks4_lat), "ks_nobs_centre": float(b.ks_nobs)}
    os.makedirs(os.path.join(out, "boot"), exist_ok=True)
    json.dump(c, open(os.path.join(out, "boot", "cell.json"), "w"), indent=1)
    print(c)


def worker(fitdir, out, task, ntasks, n):
    from isochronetoolbox.scmd.pipeline import _window   # noqa: E402  (after load puts the fit's code on the path)
    from isochronetoolbox.scmd.stats import rank2d       # noqa: E402
    c = json.load(open(os.path.join(out, "boot", "cell.json")))
    run, age, dm, ebv = c["simulation_id"], c["age_gyr"], c["distance_modulus"], c["extinction_ebv"]
    _, make = ctx.model(run, age)
    full = ctx.ast
    rows, t0 = [], time.time()
    for i in range(task, n, ntasks):
        ref = ctx.points(make(np.random.RandomState(REF_SEED + i), dm, ebv))    # n_target = n_obs, full ASTs
        ref = ref[_window(ref, ctx.s.ks_window)]
        ref_cdf = rank2d(ref) / len(ref)
        pts = big.draw(run, age, dm, ebv, seed=i, ast=full.resample(AST_SEED + i))
        cum = B.Cum(pts)
        ks, nb = B.ks_shifted(big, cum, 0.0, 0.0, return_n=True, obs=ref, obs_cdf=ref_cdf)
        rows.append({"bootstrap_number": i, "ks_statistic": ks, "n_observed": len(ref), "n_simulated": nb})
        print(f"{i}: KS {ks:.6f} (n_ref {len(ref)}, n_model {nb:.0f}) {time.time() - t0:.0f} s", flush=True)
    d = os.path.join(out, "boot")
    pd.DataFrame(rows).to_csv(os.path.join(d, f"part_{task:05d}.csv.tmp"), index=False)
    os.replace(os.path.join(d, f"part_{task:05d}.csv.tmp"), os.path.join(d, f"part_{task:05d}.csv"))


def collect(out, n):
    parts = sorted(glob.glob(os.path.join(out, "boot", "part_*.csv")))
    df = pd.concat([pd.read_csv(p) for p in parts]).sort_values("bootstrap_number")
    df.to_csv(os.path.join(out, "bootstrap_4m.csv"), index=False)
    k = df.ks_statistic.values
    rep = {**json.load(open(os.path.join(out, "boot", "cell.json"))), "n": int(len(k)), "missing": int(n - len(k)),
           "ks_mean": float(k.mean()), "ks_std": float(k.std()), "ks_median": float(np.median(k)),
           "ks_min": float(k.min()), "ks_max": float(k.max()), "ks_3sigma": float(k.mean() + 3 * k.std())}
    json.dump(rep, open(os.path.join(out, "bootstrap_4m_summary.json"), "w"), indent=1)
    print(rep)


if __name__ == "__main__":
    fitdir, out, cmd = sys.argv[1], sys.argv[2], sys.argv[3]
    if cmd == "cell":
        cell(out)
    elif cmd == "worker":
        s, ctx = B.load(fitdir)
        big = B.Big(ctx)
        worker(fitdir, out, int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]))
    elif cmd == "collect":
        collect(out, int(sys.argv[4]))
