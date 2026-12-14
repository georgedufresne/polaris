#!/usr/bin/env python3
"""T3 follow-up: which colour transformation reproduces Ying's published F606W-F814W? For his theoretical M15 isochrones
(Catherine/M15/outiso/feh227.<run>: log Teff, log g and his colour), predict F606W-F814W from (a) every PHOENIX ACS table
of Catherine/dsep3/iso/phx (Z<..>a<..>.HST_ACSWF: (V-F814W) - (V-F606W), linear in (Teff, log g)), (b) the single table
phx/F606-F814.dat (no metallicity), (c) MIST fehm225 (our BCs). Residual = his - predicted, at the TO, on the RGB at
M606 2.5 and 1.5 (his F606W), and rms over the isochrone. -> t3/colour_id.txt"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, f"{H}/t3")
from feat import BCTable
P = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/dsep3/iso/phx"
S = "/dartfs-hpc/scratch/f007058"
def theo_blocks(path):
    out, lines, i = {}, open(path).read().split("\n"), 0
    while i < len(lines):
        if lines[i].startswith("#NPTS"):
            h = lines[i + 1].lstrip("#").split(); n, age = int(h[0]), float(h[3].rstrip("."))
            out[round(age)] = np.array([[float(p[1]), float(p[4]), float(p[3]), float(p[2]), float(p[-2]), float(p[-1])]
                                        for p in (r.split() for r in lines[i + 3:i + 3 + n])])
            out[round(age)] = out[round(age)]; i += 3 + n
        else:
            i += 1
    return out
tabs = {}
for f in sorted(glob.glob(f"{P}/Z*.HST_ACSWF")):
    d = pd.read_csv(f, sep=r"\s+", comment=None)
    d.columns = [c.lstrip("#") for c in d.columns]
    tabs[os.path.basename(f).split(".")[0]] = LinearNDInterpolator(np.column_stack([np.log10(d.Teff), d.LogG]),
                                                                    d["V-F814W"] - d["V-F606W"])
d = pd.read_csv(f"{P}/F606-F814.dat", sep=r"\s+"); d.columns = [c.lstrip("#") for c in d.columns]
tabs["F606-F814.dat"] = LinearNDInterpolator(np.column_stack([np.log10(d.Teff), d.LogG]), d["F606-F814"])
mist = BCTable(f"{S}/scmd_tb/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")
L = []
for run in (10010, 10027, 10011):
    B = theo_blocks(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{run}")[12000]
    mass, logL, logT, logg, m606, col = B.T
    to = int(np.argmin(np.where(mass < 1.2, col, 9)))
    tip = int(np.argmin(m606))
    rgb = np.arange(to, tip + 1)
    def at(M, y):
        o = np.argsort(m606[rgb]); return np.interp(M, m606[rgb][o], y[rgb][o])
    hdr = open(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{run}").readlines()[1].split()
    res = []
    mm = pd.DataFrame({"initial_mass": mass, "log_L": logL, "log_Teff": logT, "log_g": logg})
    b = mist.absolute(mm); pm = np.asarray(b["F606W"] - b["F814W"])
    preds = {k: f(logT, logg) for k, f in tabs.items()}; preds["MIST fehm225"] = pm
    for k, p in preds.items():
        r = col - p
        sel = np.isfinite(r) & (m606 > 1.0) & (m606 < 6.0)
        res.append((k, r[to], at(2.5, r), at(1.5, r), np.sqrt(np.nanmean(r[sel] ** 2)), np.nanmedian(r[sel])))
    res.sort(key=lambda x: x[4])
    L.append(f"run {run} (header [Fe/H] {hdr[-2]}, [a/Fe] {hdr[-1]}), 12 Gyr, his colour minus predicted: "
             "TO / RGB(M606 2.5) / RGB(1.5) / rms / median over M606 1-6; best 8 and MIST:")
    for k, a, b2, c, rms, med in res[:8] + [x for x in res if x[0] == "MIST fehm225"]:
        L.append(f"   {k:16s} {a:+.4f} {b2:+.4f} {c:+.4f}  rms {rms:.4f}  med {med:+.4f}")
open(f"{H}/t3/colour_id.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
