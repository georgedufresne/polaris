#!/usr/bin/env python3
"""A2 audit: masses of the NGC 6791 fit stars (Gaia G 16.25-18.0, quota_sample_stars draws masses only in the isochrone
mass range with G in 16.25-18.0) at the best cells, and how the share of upper-MS vs turnoff/subgiant/giant stars
changes with the PDMF slope (-1.02 used; M92's local 0.27-0.71 Msun slope per the MakeTestCMD.f90 header)."""
import sys
import numpy as np
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable, apparent, read_isochrones, select_age   # noqa: E402

D = "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_grid_v3/code/data/ngc6791"
bc = BCTable(f"{D}/bc_mist_gaia_edr3_fehp025.npz")
for run, age, dm, e in ((20290, 9.3, 13.27, 0.19), (20850, 8.5, 13.26, 0.18), (20694, 8.0, 13.39, 0.20)):
    iso = read_isochrones(f"/dartfs-hpc/scratch/f007058/Isochrones_noco/{run}/isos/isochrones_example.txt")
    _, rows = select_age(iso, age, False)
    rows = rows[rows.isochrone_age_yr == rows.isochrone_age_yr.iloc[0]] if rows.isochrone_age_yr.nunique() > 1 else rows
    ab = bc.absolute(rows)
    ph = apparent(ab, dm, e)
    m = rows.initial_mass.values
    o = np.argsort(m); m, G, BP, RP = m[o], ph["G"][o], ph["BP"][o], ph["RP"][o]
    sel = (G >= 16.25) & (G <= 18.0)
    m_lo, m_hi = m[sel].min(), m[sel].max()
    c = BP - RP
    ito = np.argmin(np.where(m <= m_hi, c, 9))
    print(f"run {run} {age} Gyr DM {dm} E {e}: masses drawn {m_lo:.4f}-{m_hi:.4f} Msun; turnoff (bluest) {m[ito]:.4f} at G {G[ito]:.2f}")
    # share of drawn stars below the turnoff mass minus 0.02 (upper MS) for different slopes
    for a in (-2.35, -1.02, -0.5, 0.0):
        r = np.random.RandomState(0).random_sample(400000); ex = a + 1
        ms = (r * (m_hi ** ex - m_lo ** ex) + m_lo ** ex) ** (1 / ex)
        g = np.interp(ms, m, G)
        print(f"   alpha {a:+.2f}: fraction with G > G_TO + 0.5 (upper MS) {np.mean(g > G[ito] + 0.5):.4f}; "
              f"fraction brighter than G_TO - 0.3 (SGB/RGB) {np.mean(g < G[ito] - 0.3):.4f}")
