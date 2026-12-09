#!/usr/bin/env python3
"""A3 audit: extinction ratios from the MIST BC tables (CCM89 law, Rv = 3.1) for ACS/WFC F606W/F814W,
Johnson-Cousins B, V, I_C and Gaia DR2 G/BP/RP, at turnoff-like (Teff, log g, [Fe/H]).
A_X(Av) = BC_X(0) - BC_X(Av).  E(B-V)_nom = Av / 3.1; E(B-V)_star = A_B - A_V (the star's own colour excess).
Read-only on the MIST tables."""
import numpy as np

SRC = "/dartfs-hpc/scratch/f007058/mist_bc"


def load(path, cols_want):
    cols = None
    rows = []
    for line in open(path):
        if line.startswith("#"):
            if "Teff" in line and "logg" in line:
                cols = line[1:].split()
            continue
        if line.strip():
            rows.append(line.split())
    d = np.array(rows, dtype=float)
    return {c: d[:, cols.index(c)] for c in ["Teff", "logg", "[Fe/H]", "Av", "Rv"] + cols_want}


def ext(tab, band, teff, logg, av):
    k0 = (tab["Teff"] == teff) & (tab["logg"] == logg) & (tab["Av"] == 0.0)
    k1 = (tab["Teff"] == teff) & (tab["logg"] == logg) & (tab["Av"] == av)
    if k0.sum() != 1 or k1.sum() != 1:
        return np.nan
    return tab[band][k0][0] - tab[band][k1][0]


ACS = ["ACS_WFC_F606W", "ACS_WFC_F814W"]
UBV = ["Bessell_B", "Bessell_V", "Bessell_I", "Gaia_G_DR2Rev", "Gaia_BP_DR2Rev", "Gaia_RP_DR2Rev"]
print("MIST BC tables, CCM89 Rv=3.1. Av = 0.3 (E(B-V)_nom = 0.097) unless noted.")
print(f"{'feh':>6} {'Teff':>6} {'logg':>5} {'Av':>5} | {'A606/Ebv':>8} {'A814/Ebv':>8} {'E68/Ebv':>7} | "
      f"{'EBVstar/Ebv':>11} {'E(V-I)/Ebv':>10} {'E68/E(B-V)*':>11} {'E68/E(V-I)*':>11} {'A606/AV':>7} | "
      f"{'AG/Ebv':>6} {'ABP/Ebv':>7} {'ARP/Ebv':>7} {'EBPRP/EBV*':>10} {'AG/EBV*':>7}")
for tag, feh in (("fehm225", -2.25), ("fehm200", -2.0), ("fehm175", -1.75), ("fehm100", -1.0), ("fehm075", -0.75),
                 ("fehp025", 0.25)):
    a = load(f"{SRC}/HST_ACSWF/{tag}.HST_ACSWF", ACS)
    u = load(f"{SRC}/UBVRIplus_check/{tag}.UBVRIplus", UBV)
    for teff, logg in ((5000., 3.5), (5500., 4.0), (5750., 4.5), (6000., 4.0), (6250., 4.0), (6500., 4.0),
                       (6750., 4.0)):
        for av in ((0.3,) if teff != 6250. else (0.1, 0.3, 0.6)):
            ebv = av / 3.1
            a6, a8 = ext(a, ACS[0], teff, logg, av), ext(a, ACS[1], teff, logg, av)
            ab, avv, ai = (ext(u, b, teff, logg, av) for b in UBV[:3])
            ag, abp, arp = (ext(u, b, teff, logg, av) for b in UBV[3:])
            ebv_s = ab - avv
            evi_s = avv - ai
            print(f"{feh:6.2f} {teff:6.0f} {logg:5.1f} {av:5.2f} | {a6/ebv:8.3f} {a8/ebv:8.3f} {(a6-a8)/ebv:7.3f} | "
                  f"{ebv_s/ebv:11.3f} {evi_s/ebv_s:10.3f} {(a6-a8)/ebv_s:11.3f} {(a6-a8)/evi_s:11.3f} {a6/avv:7.3f} | "
                  f"{ag/ebv_s:6.3f} {abp/ebv_s:7.3f} {arp/ebv_s:7.3f} {(abp-arp)/ebv_s:10.3f} {ag/ebv_s:7.3f}")
print("columns: /Ebv = per nominal E(B-V) = Av/3.1; * = per the star's own E(B-V) = A_B - A_V (Bessell B, V);"
      " E68 = E(F606W-F814W); E(V-I) = A_V - A_Ic (Bessell V, I)")
