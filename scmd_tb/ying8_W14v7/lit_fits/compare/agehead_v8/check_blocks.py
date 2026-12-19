#!/usr/bin/env python3
"""Broken age blocks in the generated W isochrones (2026-12-19). Some v8 blocks (W ext + v8 especially) come out
truncated: e.g. e8 set 20499 at 13.5 Gyr has 675 rows starting at EEP 611 with log L = 9 (no main sequence), and its
grid unit crashed. A block is flagged when it starts above EEP 260 (the lowest-mass end is ~EEP 224-235), has fewer
than 90 % of the median row count of its 4 nearest ages, or has log L > 5 anywhere.
    check_blocks.py           -> check_blocks.txt (per variant: broken blocks, sets affected; then the list)"""
import os
import numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000"
SRC = {"b7": GC + "/{r}/isos/isochrones_example.txt", "h8": H + "/iso_h8/{r}/isos/isochrones_example.txt",
       "e8": H + "/iso_e8/{r}/isos/isochrones_example.txt"}
runs = open(f"{H}/runs_ok.txt").read().split()
lines, summary = [], []
for v, tpl in SRC.items():
    nb, sets = 0, set()
    for r in runs:
        a = pd.read_csv(tpl.format(r=r), sep=r"\s+", comment="#", header=None, usecols=[0, 1, 7])
        g = a.groupby(1)
        ages = np.array(sorted(g.groups))
        n = g.size().reindex(ages).values
        e0 = g[0].min().reindex(ages).values
        lmax = g[7].max().reindex(ages).values
        for k, age in enumerate(ages):
            nb_ = np.r_[n[max(0, k - 2):k], n[k + 1:k + 3]]
            why = []
            if e0[k] > 260: why.append(f"starts EEP {e0[k]:.0f}")
            if n[k] < 0.9 * np.median(nb_): why.append(f"{n[k]} rows vs ~{np.median(nb_):.0f}")
            if lmax[k] > 5: why.append(f"log L max {lmax[k]:.1f}")
            if why:
                nb += 1; sets.add(r)
                lines.append(f"{v} {r} {age / 1e9:5.2f} Gyr: " + "; ".join(why))
    summary.append(f"{v}: {nb} broken age blocks in {len(sets)} of {len(runs)} sets" + (f" ({' '.join(sorted(sets))})" if sets else ""))
open(f"{H}/check_blocks.txt", "w").write("\n".join(summary + [""] + lines) + "\n")
print("\n".join(summary))
