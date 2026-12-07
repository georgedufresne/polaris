#!/usr/bin/env python3
"""MIST ACS/WFC bolometric-correction tables (F606W, F814W at Av = 0, Rv = 3.1) in the npz layout the sCMD code reads
(isochronetoolbox.scmd.model.BCTable: points = (Teff, log g), bc, bands, feh, av, rv), from the raw MIST files in
/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF. Check: rebuilding fehm225 reproduces m15_grid_d4/inputs/
bc_mist_acs_wfc_fehm225.npz exactly.
Usage: make_bc.py fehm175 fehm200 ... (writes bc_mist_acs_wfc_<tag>.npz next to this script)."""
import os
import sys

import numpy as np

SRC = "/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF"
OUT = os.path.dirname(os.path.abspath(__file__))


def build(tag):
    cols = None
    rows = []
    for line in open(f"{SRC}/{tag}.HST_ACSWF"):
        if line.startswith("#"):
            if "Teff" in line and "logg" in line:
                cols = line[1:].split()
            continue
        if line.strip():
            rows.append([float(x) for x in line.split()])
    d = np.array(rows)
    av, rv = d[:, cols.index("Av")], d[:, cols.index("Rv")]
    k = (av == 0.0) & (rv == 3.1)
    pts = d[k][:, [cols.index("Teff"), cols.index("logg")]]
    bc = d[k][:, [cols.index("ACS_WFC_F606W"), cols.index("ACS_WFC_F814W")]]
    feh = np.unique(d[:, cols.index("[Fe/H]")])
    assert len(feh) == 1
    return dict(points=pts, bc=bc, bands=np.array(["F606W", "F814W"]), feh=np.float64(feh[0]), av=np.float64(0.0),
                rv=np.float64(3.1))


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        z = build(tag)
        np.savez(f"{OUT}/bc_mist_acs_wfc_{tag}.npz", **z)
        print(tag, z["points"].shape, z["feh"])
