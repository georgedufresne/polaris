#!/usr/bin/env python3
"""Same DSEP4 Monte Carlo tracks (M15 sets 10010, 10027, 10011), two isochrone codes: our pyeep (M15/iso_dsep4mc, the
m15_final_mc isochrones) vs Ying's iso2.f run on those tracks (hypo T3: t3/out/iso2.<run>); also W for the same sets
(iso_m15w1000) and Ying's own isochrones from his own tracks (Catherine/M15/outiso/feh227.<run>, 'C'). MIST BCs on
L/Teff/g for all, so only the isochrone construction (and tracks) differ. Share of stars (IMF M^-0.8) per absolute-M606
region (RGB 1.25-2.85, SGB 2.85-3.40, TO 3.40-4.20, upper MS 4.20-4.80, lower MS 4.80-5.25).
    lf_isocode.py -> lf_isocode.txt"""
import os, sys
import numpy as np
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, theo_blocks                   # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
EDGES = [1.25, 2.85, 3.40, 4.20, 4.80, 5.25]; NAMES = ["RGB", "SGB", "TO", "upMS", "loMS"]
bc = BCTable("/dartfs-hpc/scratch/f007058/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")


def frac(mass, v):
    o = np.argsort(mass); m, V = mass[o], v[o]
    tip = int(np.argmin(V)); m, V = m[:tip + 1], V[:tip + 1]
    mm = np.linspace(m[0], m[-1], 200000); VV = np.interp(mm, m, V); w = mm ** -0.8
    h = np.array([w[(VV >= a) & (VV < b)].sum() for a, b in zip(EDGES[:-1], EDGES[1:])])
    return h / h.sum()


def mag_of(arr):  # (mass, logL, logTeff, logg) -> (mass, M606)
    m, v, _ = mags(arr, bc); return m, v


out = ["M15, same var set: share of stars per region (MIST BCs on L/Teff/g); A = our tracks + pyeep, B = our tracks + "
       "Ying's iso2, C = his tracks + his iso2, W = emulator"]
for age in (12.0, 13.0, 14.0):
    acc = {k: [] for k in ("A pyeep", "B iso2 on our tracks", "C Ying (his tracks+iso2)", "W")}
    for r in (10010, 10027, 10011):
        try:
            t, rows = select_age(read_isochrones(f"/dartfs-hpc/scratch/f007058/M15/iso_dsep4mc/{r}/isos/isochrones_example.txt"), age, True)
            acc["A pyeep"].append(frac(*mag_of(rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy())))
            b = theo_blocks(f"{H}/t3/out/iso2.{r}")[round(age * 1000)]
            acc["B iso2 on our tracks"].append(frac(*mag_of(b[:, :4])))
            c = theo_blocks(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{r}")[round(age * 1000)]
            acc["C Ying (his tracks+iso2)"].append(frac(*mag_of(c[:, :4])))
            acc["W"].append(frac(*mag_of(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m15w1000/{r}/isos/isochrones_example.txt", age))))
        except Exception as ex:                                     # noqa: BLE001
            print(r, age, repr(ex)[:100])
    for k, a in acc.items():
        if a:
            a = np.median(np.array(a), axis=0)
            out.append(f"{age:4.0f} Gyr {k:26s}: " + " ".join(f"{n} {a[i]:.4f}" for i, n in enumerate(NAMES)))
txt = "\n".join(out); open(f"{Z}/lf_isocode.txt", "w").write(txt + "\n"); print(txt)
