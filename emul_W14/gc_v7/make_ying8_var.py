#!/usr/bin/env python3
"""Var files for the W v7 fits of the six other clusters of Ying et al. 2025 (ApJ 987, 52; M30, M55, NGC 4147, NGC 5053,
NGC 5466, NGC 6362), from his Zenodo deposit (doi:10.5281/zenodo.13998637, downloaded to
scmd_tb/ying8_W14v7/zenodo/<cluster>/<cluster>_MC_iso.h5). Each set's '<run>/var' table holds the 21 values of his
var file in the same order (checked on M15 run 10001: identical to M15/M15_var.tar's varfeh-227.10001).
Written like the M15 1000-set files (m15_1000/var): the first NSETS sets in run order with KTTAU 0 or 5 (W was trained on
those two only; KTTAU 1 sets are skipped), ALPHAC set to 0 (W has no core overshoot input) and deboercoef = 1 appended.
Output: <cluster lower-case>_1000/var/varfeh-<XXX>.<run>, XXX = Ying's file tag; runs_<key>.txt lists the runs.
    make_ying8_var.py CLUSTER [CLUSTER ...]"""
import os
import sys

import h5py
import numpy as np

Z = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
NSETS = 1000
# Ying's [Fe/H] tag of each cluster's var files (runmc.sh: varfeh-<intfeh>.<run>; Table 4 prior means)
TAG = {"M30": "-231", "M55": "-190", "NGC4147": "-182", "NGC5053": "-225", "NGC5466": "-200", "NGC6362": "-108"}
NAMES = ["FeH", "Yprim", "alphafe", "CMIXLA", "FGRY", "FGRZ", "KTTAU", "ALPHAE", "ALPHAC", "SSTANDARD(1) -- PP",
         "SSTANDARD(2) -- He3+He3", "SSTANDARD(3) -- He3+He4", "SSTANDARD(4) -- P+C12", "SSTANDARD(5) -- P+C13",
         "SSTANDARD(6) -- P+N14", "SSTANDARD(7) -- P+O16", "alexcoef", "opalcoef2", "talphacoef", "plascoef", "cocoef"]


def main():
    for cl in sys.argv[1:]:
        key = cl.lower()
        out = f"{G}/{key}_1000/var"
        os.makedirs(out, exist_ok=True)
        f = h5py.File(f"{Z}/{cl}/{cl}_MC_iso.h5", "r")
        runs = sorted(f.keys(), key=int)
        keep, nk = [], {0: 0, 1: 0, 5: 0}
        for r in runs:
            g = f[f"{r}/var"]
            names = [x.decode() for x in g["block0_items"][()]]
            assert names == NAMES, (cl, r, names)
            v = g["block0_values"][()][0]
            kt = int(round(v[6]))
            nk[kt] = nk.get(kt, 0) + 1
            if kt not in (0, 5) or len(keep) >= NSETS:
                continue
            v = v.copy()
            v[8] = 0.0                                    # ALPHAC
            lines = [f"{v[0]:9.6f}     FeH"]
            for x, nm in zip(v[1:], NAMES[1:]):
                lines.append(f"{int(x):2d}            {nm}" if nm == "KTTAU" else f"{x:9.6f}     {nm}")
            lines.append(f"{1.0:9.6f}     deboercoef")
            open(f"{out}/varfeh{TAG[cl]}.{r}", "w").write("\n".join(lines) + "\n")
            keep.append(r)
        open(f"{G}/runs_{key}w1000.txt", "w").write("".join(f"{r}\n" for r in keep))
        fe = np.array([f[f"{r}/var/block0_values"][0, 0] for r in keep])
        af = np.array([f[f"{r}/var/block0_values"][0, 2] for r in keep])
        print(f"{cl}: {len(runs)} sets (KTTAU 0/1/5 = {nk[0]}/{nk[1]}/{nk[5]}); wrote {len(keep)} KTTAU 0/5 sets, runs "
              f"{keep[0]}-{keep[-1]}; [Fe/H] {fe.mean():+.3f} +- {fe.std():.3f}; [a/Fe] values "
              f"{dict(zip(*np.unique(af, return_counts=True)))}", flush=True)


if __name__ == "__main__":
    main()
