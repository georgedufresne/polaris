"""Main grid: per nominal E(B-V) extinction ratios for ACS F606W/F814W, Bessell B/V/I, Gaia DR2/EDR3.
Writes L0_scripts/grid_ext.csv (one row per grid/Teff/logg/law/R_V/E)."""
import sys, os, csv
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L0_scripts")
from synphot_ext import *
BANDS = ["F606W", "F814W", "B", "V", "I", "G2", "BP2", "RP2", "G3", "BP3", "RP3"]
EBVS = [0.01, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]
out = open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L0_scripts/grid_ext.csv", "w", newline="")
w = csv.writer(out)
w.writerow(["grid", "feh", "alpha", "teff", "logg", "law", "rv", "ebv_nom"] + [f"A_{b}" for b in BANDS])
n = 0
for g, feh in GRIDS.items():
    alpha = 0.4 if "a" in g[3:] else 0.0
    for T in range(4250, 7001, 250):
        for lg in (2.0, 2.5, 3.5, 4.0, 4.5):
            f = spec_file(g, T, lg)
            if f is None:
                continue
            fl = spec_on_grid(f)
            for law in ("CCM89", "O94", "F99"):
                for rv in (2.9, 3.1, 3.3):
                    for e in EBVS:
                        m = ext_mags(fl, law, rv, e, BANDS)
                        w.writerow([g, feh, alpha, T, lg, law, rv, e] + [f"{m[b]:.6f}" for b in BANDS])
                        n += 1
out.close()
print("rows", n)
