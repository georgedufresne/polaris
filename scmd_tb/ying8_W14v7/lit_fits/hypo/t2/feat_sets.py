#!/usr/bin/env python3
"""T2 step 1: morphology features of every Monte Carlo set at fixed ages (feature code = lit_fits/why/same_physics.py,
copied in hypo/code/feat.py), with the set's var inputs.
  feat_sets.py ying CL [START STOP]   Ying's Zenodo isochrones zenodo/<CL>/<CL>_MC_iso.h5 (his PHOENIX magnitudes), all
                                      sets in key order [START:STOP] (both cocoef halves; flag in the output)
  feat_sets.py w CL [START STOP]      W isochrones emul_W14/gc_v7/iso_<cl>w1000 + the fit's MIST table, var gc_v7/<cl>_1000/var
  feat_sets.py d4 M15 [START STOP]    DSEP4 real-track M15 isochrones M15/iso_dsep4mc + fehm225 MIST, var M15/dsep4/var
Appends to t2/feat_<kind>_<CL>.csv (rows already present are skipped), so the work can be split into < 5 min pieces."""
import glob
import os
import sys
import time

import numpy as np
import pandas as pd

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from feat import BCTable, feats, mags, w_block, y_block                               # noqa: E402

S = "/dartfs-hpc/scratch/f007058"
E8 = f"{S}/scmd_tb/ying8_W14v7"
AGES = (12.0, 14.0)
VARN = ["FeH", "Yprim", "alphafe", "CMIXLA", "FGRY", "FGRZ", "KTTAU", "ALPHAE", "ALPHAC", "S1_pp", "S2_He3He3",
        "S3_He3He4", "S4_pC12", "S5_pC13", "S6_pN14", "S7_pO16", "alexcoef", "opalcoef2", "talphacoef", "plascoef",
        "cocoef"]
WVAR = {"M30": ("m30_1000", "231", "iso_m30w1000", "fehm225"), "M55": ("m55_1000", "190", "iso_m55w1000", "fehm200"),
        "NGC4147": ("ngc4147_1000", "182", "iso_ngc4147w1000", "fehm175"),
        "NGC5466": ("ngc5466_1000", "200", "iso_ngc5466w1000", "fehm200")}


def read_var(path):
    vals = [float(l.split()[0]) for l in open(path) if l.strip()]
    return dict(zip(VARN, vals[:21]))


def main():
    kind, cl = sys.argv[1], sys.argv[2]
    a, b = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, None)
    out = f"{H}/t2/feat_{kind}_{cl}.csv"
    done = set(pd.read_csv(out, usecols=["run"]).run) if os.path.exists(out) else set()
    t0, rows = time.time(), []
    if kind == "ying":
        import h5py
        h5 = h5py.File(f"{S}/M15/zenodo_ying2025/M15_MC_iso.h5" if cl == "M15" else f"{E8}/zenodo/{cl}/{cl}_MC_iso.h5", "r")
        keys = sorted(h5.keys(), key=int)[a:b]
        for k in keys:
            r = int(k)
            if r in done:
                continue
            v = dict(zip(VARN, h5[f"{k}/var/block0_values"][0, :21]))
            for age in AGES:
                try:
                    f = feats(*y_block(h5, r, age))
                except Exception as ex:
                    f = {"err": str(ex)[:60]}
                rows.append(dict(run=r, age=age, **v, **f))
    else:
        if kind == "w":
            vd, tag, isod, bct = WVAR[cl]
            var = f"{S}/emul_W14/gc_v7/{vd}/var/varfeh-{tag}.{{run}}"
            iso = f"{S}/emul_W14/gc_v7/{isod}/{{run}}/isos/isochrones_example.txt"
            bc = BCTable(f"{E8}/inputs/bc/bc_mist_acs_wfc_{bct}.npz")
            runs = sorted(int(os.path.basename(p)) for p in glob.glob(f"{S}/emul_W14/gc_v7/{isod}/*")
                          if os.path.basename(p).isdigit())
        else:
            var = f"{S}/M15/dsep4/var/varfeh-227.{{run}}"
            iso = f"{S}/M15/iso_dsep4mc/{{run}}/isos/isochrones_example.txt"
            bc = BCTable(f"{S}/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")
            runs = sorted(int(x) for x in open(f"{S}/scmd_tb/m15_final_mc_refined/runs.txt").read().split())
        for r in runs[a:b]:
            if r in done or not os.path.exists(iso.format(run=r)):
                continue
            v = read_var(var.format(run=r))
            if kind == "d4":
                d = np.loadtxt(iso.format(run=r), comments="#", usecols=(1, 2, 7, 10, 12))
            for age in AGES:
                try:
                    if kind == "w":
                        blk = w_block(iso.format(run=r), age)
                    else:
                        blk = d[np.abs(d[:, 0] - age * 1e9) < 1e3][:, 1:]
                    f = feats(*mags(blk, bc))
                except Exception as ex:
                    f = {"err": str(ex)[:60]}
                rows.append(dict(run=r, age=age, **v, **f))
            if time.time() - t0 > 240:
                print("time budget reached at run", r)
                break
    if rows:
        df = pd.DataFrame(rows)
        df.to_csv(out, mode="a", header=not os.path.exists(out), index=False)
    print(f"{kind} {cl}: {len(rows) // len(AGES)} sets added in {time.time() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    main()
