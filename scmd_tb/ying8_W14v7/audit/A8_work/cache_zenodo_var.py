#!/usr/bin/env python3
"""Cache the var table (21 MC inputs) of every set in M. Ying's Zenodo HDF5 for one cluster to
A8_work/zvar_<CL>.csv (read-only on the HDF5).   cache_zenodo_var.py <CL>"""
import sys

import h5py
import numpy as np
import pandas as pd

cl = sys.argv[1]
h = h5py.File(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/{cl}/{cl}_MC_iso.h5", "r")
keys = list(h.keys())
cols = [c.decode() for c in h[f"{keys[0]}/var/block0_items"][:]]
v = np.array([h[f"{k}/var/block0_values"][0] for k in keys])
d = pd.DataFrame(v, columns=cols)
d.insert(0, "mc_num", [int(k) for k in keys])
d.to_csv(f"/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_work/zvar_{cl}.csv", index=False)
print(cl, len(d))
