#!/usr/bin/env python3
"""T5 login-node check: how much the BC table alone changes the morphology features of W isochrones (same var set, age).
For 12 sampled runs per T5 fit at 12 and 16 Gyr: features with (a) the production node table, (b) MIST interpolated to
the run's own [Fe/H], (c) MIST at the run's [M/H] (the T5 table). Differences (c)-(a) = the T5 change; (b)-(a) = the
interpolation part of it; (c)-(b) = the alpha part. -> t5/bc_effect.txt"""
import sys
import numpy as np
import pandas as pd
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, f"{H}/t5")
from feat import BCTable, feats, mags, w_block                                          # noqa
import importlib.util
spec = importlib.util.spec_from_file_location("mk", f"{H}/t5/make_bc_mh.py")
mr = pd.read_csv(f"{H}/t5/mh_runs.csv")
sys.argv = ["x"]
from hypo_rescore import FITS, load_setup_dict                                         # noqa
src = open(f"{H}/t5/make_bc_mh.py").read().split("rec = []")[0]
ns = {}; exec(src, ns)                                                                  # table() and NODES only
import os, tempfile
out = []
for fit, g in mr.groupby("fit"):
    setup = load_setup_dict(f"{FITS[fit]['dir']}/setup.json")
    bc_node = BCTable(setup["bc"])
    for r in g.run.values[::25][:12]:
        row = g[g.run == r].iloc[0]
        tb, *_ = ns["table"](round(row.feh, 2))
        p = f"{tempfile.gettempdir()}/hypo_bc_{os.getpid()}.npz"; np.savez(p, **tb); bc_feh = BCTable(p); os.remove(p)
        bc_mh = BCTable(f"{H}/t5/bc/bc_mist_acs_wfc_mh{row.mh:+.2f}.npz")
        for age in (12.0, 16.0):
            d = w_block(setup["iso"].format(run=r), age)
            fa, fb, fc = (feats(*mags(d, b)) for b in (bc_node, bc_feh, bc_mh))
            out.append(dict(fit=fit, run=r, age=age, feh=row.feh, afe=row.afe, mh=row.mh,
                            **{f"T5_{k}": fc[k] - fa[k] for k in fa}, **{f"interp_{k}": fb[k] - fa[k] for k in fa},
                            **{f"alpha_{k}": fc[k] - fb[k] for k in fa}))
df = pd.DataFrame(out)
df.to_csv(f"{H}/t5/bc_effect.csv", index=False)
K = ["to_c", "to_m", "sgb_m", "gap", "ms_c", "rgb2.5_rel", "rgb1.5_rel"]
L = ["T5 BC effect on W isochrone features (median over runs; [M/H] table minus production node table; in brackets"
     " the [Fe/H]-interpolation part / the alpha part)"]
for (fit, age), x in df.groupby(["fit", "age"]):
    L.append(f"{fit} {age:.0f} Gyr ({len(x)} runs, [M/H]-node {np.median(x.mh):+.2f}): " + "; ".join(
        f"{k} {x['T5_' + k].median():+.4f} ({x['interp_' + k].median():+.4f}/{x['alpha_' + k].median():+.4f})" for k in K))
open(f"{H}/t5/bc_effect.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
