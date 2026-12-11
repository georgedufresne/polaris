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



# F10 verify: same toy, but apply the real-data cleaning cut (|d_perp| <= 0.05 in the plane normalised by the fixed
# NGC 6791 scales 0.85331 colour, 3.41161 G) to the model stars, measured from the binary-free ridge (isochrone + offsets).
# Offsets/sigma taken from A1_ngc6791_binary_toy.txt (dc -0.050, dg +0.130, sigma_c 0.02).
from scipy.spatial import cKDTree
CS, MS = 1.7554049999999997 - 0.9020960000000002, 18.999708 - 15.588097
dc, dg, sc = -0.050, 0.130, 0.02
mm = np.linspace(mlo, mhi, 20000)
ridge = np.column_stack([(fB(mm) - fR(mm) + dc) / CS, (fG(mm) + dg) / MS])
tree = cKDTree(ridge)
def clean(X, cut=0.05):
    d, _ = tree.query(np.column_stack([X[:, 0] / CS, X[:, 1] / MS]))
    return X[d <= cut]
def model_clean(rs, fb, sc_, cut=0.05):
    out = []; have = 0
    while have < n:
        X = clean(model(rs, fb, sc_, dc, dg), cut)
        out.append(X); have += len(X)
    return np.vstack(out)[:n]
print("obs (binary-free mock) frac within cut:", len(clean(O)) / n)
for fb in (0.0, 0.25, 0.543):
    X = model(np.random.RandomState(7), fb, sc, dc, dg)
    print(f"f={fb}: fraction of model stars kept by cut {len(clean(X))/len(X):.3f}")
rows = []
for sc_ in (0.02, 0.025):
    for fb in (0.0, 0.25, 0.543):
        ks_raw = [ks_2d(O, model(np.random.RandomState(1000 + k), fb, sc_, dc, dg))[0] for k in range(8)]
        ks_cut = [ks_2d(O, model_clean(np.random.RandomState(1000 + k), fb, sc_))[0] for k in range(8)]
        rows.append((sc_, fb, np.mean(ks_raw), np.std(ks_raw), np.mean(ks_cut), np.std(ks_cut)))
        print(rows[-1], flush=True)
print(pd.DataFrame(rows, columns=["sigma_c", "f_bin", "KS_nocut", "sd", "KS_cut005", "sd_cut"]).to_string(index=False, float_format=lambda v: f"{v:.4f}"))
