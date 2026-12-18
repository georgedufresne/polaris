#!/usr/bin/env python3
"""Age-head sensitivity: the production W isochrone generator (gc_v7/gen_gc_iso.py) with ONE change, the age head:
age_head_v6.pt instead of age_head_v7.pt (same W v1.4 flow, same physics: var_wym, z-factor 1.0). Arguments are passed
straight to gen_gc_iso.py."""
import os, runpy, sys
V = "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_fcfac3c_v7"
sys.path.insert(0, V)
import predict_W  # noqa: E402
predict_W.MODELS["v14"]["age"] = os.path.join(V, "data/model/DSEE_W_v14/age_head_v6.pt")
sys.argv = ["gen_gc_iso.py"] + sys.argv[1:]
runpy.run_path("/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/gen_gc_iso.py", run_name="__main__")
