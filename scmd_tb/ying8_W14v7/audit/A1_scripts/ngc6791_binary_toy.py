"""A1 audit, NGC 6791: how much does a binary population change the Gaia 2D KS?  A toy, not the pipeline.

"Observed" = the MIST referee mock (mist_DM13.350_EBV0.200_age8.3Gyr_001.csv, made from MIST_iso_69fabe31b133a.iso
with zero binaries, quota sampling, G 16.25-18.0).  Models = the same MIST isochrone, Gaia EDR3 BCs from the cached
MIST UBVRIplus table ([Fe/H] = +0.25), extinction coefficients and apparent-modulus convention of the referee script,
IMF slope -1.02, binaries with probability f and q uniform in [0.5, 1] (the GC code's recipe), Gaussian errors whose
width (sigma_c in BP-RP, sigma_c/2 in G) is first tuned so that f = 0 matches the mock best.  As many model stars in
G 16.25-18.0 as the mock has.  KS = stats.ks_2d (95th percentile) of the frozen GC code.  Read-only; prints a table.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.interpolate import LinearNDInterpolator, interp1d

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.stats import ks_2d  # noqa: E402
from fidanka.bolometric.load import load_bol_table  # noqa: E402

D = "/dartfs-hpc/rc/home/8/f007058/NGC6791_referee_isochrones_sCMDs/"
obs = pd.read_csv(D + "mist_DM13.350_EBV0.200_age8.3Gyr_001.csv")
obs = obs[(obs.Gmag >= 16.25) & (obs.Gmag <= 18.0)]
O = np.column_stack([obs.BP_RP.values, obs.Gmag.values])
n = len(O)
iso = pd.read_csv(D + "MIST_iso_69fabe31b133a.iso", sep=r"\s+", comment="#", header=None, usecols=[0, 2, 8, 13, 16],
                  names=["EEP", "m", "logL", "logT", "logg"])
iso = iso[iso.EEP < 707].reset_index(drop=True)
bol = list(load_bol_table(os.path.expanduser("~/.fidanka/bol/MIST/UBVRIplus/fehp025.UBVRIplus")).values())[0]
F = ["Gaia_G_EDR3", "Gaia_BP_EDR3", "Gaia_RP_EDR3"]
bol = bol.dropna(subset=F)
ebv, dm_app = 0.20, 13.35
A = {"Gaia_G_EDR3": 2.740, "Gaia_BP_EDR3": 3.374, "Gaia_RP_EDR3": 2.035}
mbol = 4.75 - 2.5 * iso.logL.values
mag = {}
for b in F:
    bc = LinearNDInterpolator(bol[["Teff", "logg"]].values, bol[b].values)(10 ** iso.logT.values, iso.logg.values)
    mag[b] = mbol - bc + A[b] * ebv + dm_app - A["Gaia_G_EDR3"] * ebv
ok = np.isfinite(mag["Gaia_G_EDR3"]) & np.isfinite(mag["Gaia_BP_EDR3"]) & np.isfinite(mag["Gaia_RP_EDR3"])
m = iso.m.values[ok]
o = np.argsort(m)
m = m[o]
G, BP, RP = (mag[b][ok][o] for b in F)
fG, fB, fR = (interp1d(m, x, fill_value="extrapolate") for x in (G, BP, RP))
w = (G >= 16.25 - 0.3) & (G <= 18.0 + 0.3)
mlo, mhi = m[w].min(), m[w].max()
e = -1.02 + 1.0


def model(rs, fb, sc, dc=0.0, dg=0.0):
    out = []
    have = 0
    while have < n:
        k = 4 * n
        ms = (rs.random_sample(k) * (mhi ** e - mlo ** e) + mlo ** e) ** (1 / e)
        g, bp, rp = fG(ms), fB(ms), fR(ms)
        bb = rs.random_sample(k) <= fb
        m2 = (0.5 + 0.5 * rs.random_sample(int(bb.sum()))) * ms[bb]
        for arr, f in ((g, fG), (bp, fB), (rp, fR)):
            arr[bb] = -2.5 * np.log10(10 ** (-0.4 * arr[bb]) + 10 ** (-0.4 * f(m2)))
        c = bp - rp + dc + sc * rs.standard_normal(k)
        g = g + dg + 0.5 * sc * rs.standard_normal(k)
        keep = (g >= 16.25) & (g <= 18.0)
        out.append(np.column_stack([c[keep], g[keep]]))
        have += keep.sum()
    return np.vstack(out)[:n]


print(f"mock stars in G 16.25-18.0: {n}; isochrone mass range {mlo:.3f}-{mhi:.3f}")
print("median colour offset mock - isochrone (MS, G 17.5-18):",
      np.median(O[(O[:, 1] > 17.5), 0] - fB(interp1d(G[m < mhi], m[m < mhi])(O[(O[:, 1] > 17.5), 1]))
                + fR(interp1d(G[m < mhi], m[m < mhi])(O[(O[:, 1] > 17.5), 1]))))
# my BCs/extinction do not reproduce the mock's zero point exactly: fit a colour and G offset first (f = 0)
best = None
for dc in np.arange(-0.08, -0.035, 0.01):
    for dg in np.arange(-0.12, 0.121, 0.04):
        ks = np.mean([ks_2d(O, model(np.random.RandomState(100 + k), 0.0, 0.02, dc, dg))[0] for k in range(2)])
        if best is None or ks < best[2]:
            best = (dc, dg, ks)
dc0, dg0 = best[0], best[1]
for dc in dc0 + np.arange(-0.006, 0.0061, 0.003):
    for dg in dg0 + np.arange(-0.02, 0.021, 0.01):
        ks = np.mean([ks_2d(O, model(np.random.RandomState(100 + k), 0.0, 0.02, dc, dg))[0] for k in range(2)])
        if ks < best[2]:
            best = (dc, dg, ks)
dc, dg = best[0], best[1]
print(f"offsets: d(BP-RP) = {dc:.3f}, dG = {dg:.3f}, KS = {best[2]:.4f}")
best = None
for sc in (0.005, 0.01, 0.02, 0.03):
    ks = [ks_2d(O, model(np.random.RandomState(100 + k), 0.0, sc, dc, dg))[0] for k in range(3)]
    print(f"tune sigma_c={sc}: KS(f=0) = {np.mean(ks):.4f} +- {np.std(ks):.4f}")
    if best is None or np.mean(ks) < best[1]:
        best = (sc, np.mean(ks))
sc = best[0]
rows = []
for fb in (0.0, 0.02, 0.1, 0.25, 0.35, 0.543):
    ks = [ks_2d(O, model(np.random.RandomState(1000 + k), fb, sc, dc, dg))[0] for k in range(12)]
    rows.append((fb, np.mean(ks), np.std(ks)))
print(f"sigma_c = {sc}")
print(pd.DataFrame(rows, columns=["f_bin", "KS_mean", "KS_sd"]).to_string(index=False, float_format=lambda v: f"{v:.4f}"))
