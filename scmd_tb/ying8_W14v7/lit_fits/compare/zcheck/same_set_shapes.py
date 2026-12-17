#!/usr/bin/env python3
"""Same physics set, same age, same colours: isochrone shape of every M30 model we have, minus Ying's own isochrone.
Colours: Ying's transformation (VandenBerg & Clem + Sirianni) at the SET's own [Fe/H], [a/Fe] (hypo t9 tables, as his
iso2.f does), applied to log L / Teff / g of our models; Ying's isochrone = his published Zenodo magnitudes.
Models (runs.txt of this folder; the DSEP4 variants exist for the 5 test sets only):
  W_prod   W v1.4 as fitted (emul_W14/gc_v7/iso_m30w1000; --z-factor 1.121 = our getz, 0.05 dex below Ying's Z)
  W_prodC  the same W isochrone through the fit's single cluster table (bc_vcs_acs_wfc_M30.npz: V&C at -2.31 + 0.5*0.4)
  W_z1     W at Ying's Z (iso_w_z1, --z-factor 1.0; only change)
  D4_a15   DSEP4 Monte Carlo, alexcoef 1.5 (Ying's 2024 hack), our getz       (ying8_d4mc/M30_t4alex15)
  D4_mz    DSEP4 Monte Carlo, Martin's getz (Ying's Z), var alexcoef        (ying8_d4mc/M30_t4mz)
  D4_a15mz DSEP4 Monte Carlo, both: Ying's Z and his alexcoef hack           (ying8_d4mc/M30_t4alex15mz)
Features (hypo/code/feat.py, WHY.md 2b): TO colour/F606W, SGB F606W, TO-SGB gap, MS colour, RGB(M606 2.5)-TO.
The gap's age slope from Ying's own isochrones (12 -> 14 Gyr) converts gap offsets to Gyr.
    same_set_shapes.py -> same_set_shapes.txt / .csv"""
import os
import sys

import h5py
import numpy as np
import pandas as pd

E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, feats, mags, w_block, y_block  # noqa: E402
from hypo_rescore import read_var  # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402

Z = os.path.dirname(os.path.abspath(__file__))
D4 = "/dartfs-hpc/scratch/f007058/ying8_d4mc"
VAR = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}"
T9 = f"{H}/t9"
CLUSTER_BC = f"{E8}/inputs/bc/bc_vcs_acs_wfc_M30.npz"
MODELS = {"W_prod": "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt",
          "W_z1": f"{Z}/iso_w_z1/{{run}}/isos/isochrones_example.txt",
          "D4_a15": f"{D4}/M30_t4alex15/iso/{{run}}/isos/isochrones_example.txt",
          "D4_mz": f"{D4}/M30_t4mz/iso/{{run}}/isos/isochrones_example.txt",
          "D4_a15mz": f"{D4}/M30_t4alex15mz/iso/{{run}}/isos/isochrones_example.txt"}
AGES = (12.0, 14.0, 16.0)
K = [("to_c", "TO col"), ("to_m", "TO F606W"), ("sgb_m", "SGB F606W"), ("gap", "TO-SGB gap"), ("ms_c", "MS col"),
     ("rgb2.5_rel", "RGB2.5-TO")]


def vcs_table(run):
    v = read_var(VAR.format(run=run))
    p = f"{T9}/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz"
    if not os.path.exists(p):
        import subprocess
        subprocess.run([sys.executable, f"{T9}/make_vcs_bc.py", f"{round(v['FeH'], 2):.2f}", f"{round(v['alphafe'], 2):.2f}", p],
                       check=True, capture_output=True)
    return p, v


def d4_block(path, age):
    a, rows = select_age(read_isochrones(path), age, True)
    if abs(a - age * 1e9) > 1e6:
        raise ValueError(f"no {age} Gyr block")
    return rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy()


runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()]
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
cbc = BCTable(CLUSTER_BC)
rec, cache = [], {}
for r in runs:
    p, v = vcs_table(r)
    bc = BCTable(p)
    for age in AGES:
        try:
            fy = feats(*y_block(h5, r, age))
        except Exception as ex:                                       # noqa: BLE001
            print(r, age, "Ying block missing:", repr(ex)[:60]); continue
        row = dict(run=r, age=age, FeH=v["FeH"], afe=v["alphafe"], mlt=v["CMIXLA"], cocoef=v["cocoef"],
                   **{f"Y_{k}": fy[k] for k, _ in K})
        for name, tpl in MODELS.items():
            f = tpl.format(run=r)
            if not os.path.exists(f):
                continue
            try:
                d = w_block(f, age) if name.startswith("W") else d4_block(f, age)
                fm = feats(*mags(d, bc))
                row.update({f"{name}_{k}": fm[k] - fy[k] for k, _ in K})
                if name == "W_prod":
                    fc = feats(*mags(d, cbc))
                    row.update({f"W_prodC_{k}": fc[k] - fy[k] for k, _ in K})
            except Exception as ex:                                   # noqa: BLE001
                print(r, age, name, "skip:", repr(ex)[:80])
        rec.append(row)
d = pd.DataFrame(rec)
d.to_csv(f"{Z}/same_set_shapes.csv", index=False)

out = ["M30, same set and age, Ying's colour transformation at each set's composition; MODEL minus YING, median over sets",
       f"sets: {len(runs)} ({', '.join(map(str, runs))}); DSEP4 variants exist for the first 5"]
# Ying's own age slopes (per Gyr, 12 -> 14) to translate offsets into age
sl = {k: ((d[d.age == 14.0].set_index("run")[f"Y_{k}"] - d[d.age == 12.0].set_index("run")[f"Y_{k}"]) / 2).median() for k, _ in K}
out.append("Ying's own slope per Gyr (12->14): " + "; ".join(f"{lab} {sl[k]:+.4f}" for k, lab in K))
names = ["W_prod", "W_prodC", "W_z1", "D4_a15", "D4_mz", "D4_a15mz"]
for subset, sel in (("all sets", d), ("5 test sets", d[d.run.isin(runs[:5])])):
    out.append(f"\n-- {subset}")
    for age in AGES:
        x = sel[sel.age == age]
        for n in names:
            c = f"{n}_gap"
            if c not in x or x[c].notna().sum() == 0:
                continue
            xx = x[x[c].notna()]
            gap_gyr = -xx[c].median() / sl["gap"] if sl["gap"] else np.nan
            out.append(f"{age:4.0f} Gyr {n:9s} ({len(xx):2d}): " + "; ".join(f"{lab} {xx[f'{n}_{k}'].median():+.4f}" for k, lab in K)
                       + f"   [gap offset = {gap_gyr:+.1f} Gyr of Ying's age]")
txt = "\n".join(out)
open(f"{Z}/same_set_shapes.txt", "w").write(txt + "\n")
print(txt)
