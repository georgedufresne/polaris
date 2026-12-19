#!/usr/bin/env python3
"""W isochrones for the age-head v8 test (2026-12-19; user: "redownload the age head ... then do another test").
The production generator (emul_W14/gc_v7/gen_gc_iso.py: m30w1000 = the production M30 var files, ages 8-17 in 0.1,
z-factor 1.121, cond zero, 1200 masses) with predict_W / isochrone_W from CONF1DENCE-W commit 5fc61d1 (2026-12-18) and
one of three (flow, age head) pairs:
  b7  interim W v1.4 flow (fcfac3c, md5 37707b34) + age_head_v7.pt  = production; must reproduce iso_m30w1000 exactly
  h8  interim W v1.4 flow                          + age_head_v8.pt  = the age head alone changed
  e8  W ext (5fc61d1, md5 336e3b9a)                + age_head_v8.pt  = the new default package
gen_gc_iso.py's own sys.path line points at the old package; the modules imported here first are the ones it uses.
    gen_v8.py VARIANT [gen_gc_iso.py arguments]"""
import os, runpy, sys
N = "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_5fc61d1"
O = "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_fcfac3c_v7"
VAR = {"b7": (f"{O}/data/model/DSEE_W_v14/W_v14.pt", f"{N}/data/model/DSEE_W_v14/age_head_v7.pt"),
       "h8": (f"{O}/data/model/DSEE_W_v14/W_v14.pt", f"{N}/data/model/DSEE_W_v14/age_head_v8.pt"),
       "e8": (f"{N}/data/model/DSEE_W_v14/W_v14.pt", f"{N}/data/model/DSEE_W_v14/age_head_v8.pt")}
v = sys.argv[1]
sys.path.insert(0, N)
import predict_W  # noqa: E402
import isochrone_W  # noqa: E402,F401
assert os.path.dirname(os.path.abspath(predict_W.__file__)) == N
predict_W.MODELS["v14"]["ckpt"], predict_W.MODELS["v14"]["age"] = VAR[v]
print(f"gen_v8 variant {v}: flow {VAR[v][0]}, age head {VAR[v][1]}", flush=True)
sys.argv = ["gen_gc_iso.py"] + sys.argv[2:]
runpy.run_path("/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/gen_gc_iso.py", run_name="__main__")
