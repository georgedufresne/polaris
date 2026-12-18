#!/usr/bin/env python3
"""Is it the mass (the age head)? For the same set and age, the stellar mass on the lower giant branch (M_F606W = 2.5 and
3.0, Ying's colours at the set's composition) is the isochrone's clock. Compare W (as fitted; our Z), real DSEP4 tracks
(5 test sets: our Z with alexcoef 1.5, Ying's Z, both) and Ying's own isochrones. The mass offset is converted to an age
offset with Ying's own dM/dt of the same set. If W labels ages right, W's mass at "16 Gyr" equals the real tracks' mass at
16 Gyr (up to the Z difference).
    mass_clock.py -> mass_clock.txt"""
import os, sys
import h5py, numpy as np
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block            # noqa: E402
from hypo_rescore import read_var                            # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
D4 = "/dartfs-hpc/scratch/f007058/ying8_d4mc"
M = {"W (as fitted, our Z)": "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt",
     "W at Ying's Z": f"{Z}/iso_w_z1/{{run}}/isos/isochrones_example.txt",
     "DSEP4 our Z, alexcoef 1.5": f"{D4}/M30_t4alex15/iso/{{run}}/isos/isochrones_example.txt",
     "DSEP4 Ying's Z": f"{D4}/M30_t4mz/iso/{{run}}/isos/isochrones_example.txt",
     "DSEP4 Ying's Z, alexcoef 1.5": f"{D4}/M30_t4alex15mz/iso/{{run}}/isos/isochrones_example.txt"}
AGES = (12.0, 14.0, 15.0, 16.0)


def rgb_mass(mass, v, c, mags_at=(2.5, 3.0)):
    o = np.argsort(mass); mass, v, c = mass[o], v[o], c[o]
    tip = int(np.argmin(v)); mass, v, c = mass[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(mass < 1.2, c, 9)))
    j = i + int(np.argmax(c[i:] >= c[i] + 0.05))                 # past the subgiant knee
    vv, mm = v[j:], mass[j:]
    oo = np.argsort(vv)
    return [float(np.interp(x, vv[oo], mm[oo])) if vv.min() < x < vv.max() else np.nan for x in mags_at]


runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()]
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
res = {k: {a: [] for a in AGES} for k in M}
yslope = []
for r in runs:
    v = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
    bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz")
    ym = {a: rgb_mass(*y_block(h5, r, a)) for a in AGES}
    sl = (ym[14.0][0] - ym[12.0][0]) / 2.0                        # Ying's dM/dt (Msun/Gyr) at M606 2.5, this set
    yslope.append(sl)
    for k, tpl in M.items():
        f = tpl.format(run=r)
        if not os.path.exists(f):
            continue
        for a in AGES:
            try:
                if k.startswith("W"):
                    d = w_block(f, a)
                else:
                    t, rows = select_age(read_isochrones(f), a, True)
                    d = rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy()
                mm = rgb_mass(*mags(d, bc))
                res[k][a].append((mm[0] - ym[a][0], (mm[0] - ym[a][0]) / sl))
            except Exception as ex:                                # noqa: BLE001
                pass
out = [f"M30, same set and age: giant-branch mass (M_F606W 2.5) of MODEL minus Ying's isochrone; Ying's dM/dt median "
       f"{np.median(yslope):+.4f} Msun/Gyr; age-equivalent = mass offset / Ying's dM/dt of the set (positive = MODEL "
       f"looks YOUNGER at the label, i.e. a fit with it needs an older label)"]
for k in M:
    for a in AGES:
        x = np.array(res[k][a])
        if len(x) == 0:
            continue
        out.append(f"{a:4.0f} Gyr {k:30s} ({len(x):2d} sets): dM {np.median(x[:, 0]):+.4f} Msun  = {-np.median(x[:, 1]):+.2f} Gyr of label "
                   f"(16-84 % {-np.percentile(x[:, 1], 84):+.2f} .. {-np.percentile(x[:, 1], 16):+.2f})")
txt = "\n".join(out); open(f"{Z}/mass_clock.txt", "w").write(txt + "\n"); print(txt)
