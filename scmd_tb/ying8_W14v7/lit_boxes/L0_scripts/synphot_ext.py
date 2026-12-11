#!/usr/bin/env python3
"""L0: own synthetic-photometry extinction coefficients.

Castelli & Kurucz ATLAS9 ODFNEW fluxes (downloaded, untrusted data, read only as numbers) x filter curves from the SVO
filter profile service x extinction laws CCM89, O'Donnell 1994 (optical, CCM IR/UV) and Fitzpatrick 1999, implemented
here from the published formulae.

A_X(E) = -2.5 log10( int F_lam 10^(-0.4 A_lam) W dlam / int F_lam W dlam ),  A_lam = E_nom * k_law(lam; R_V)
W = T * lam for photon-counting curves (ACS, Gaia DR3), T for energy curves (Bessell 1990); Gaia DR2 curves: both.
E_nom = the law's nominal E(B-V) (A_V,nom = R_V E_nom). E(B-V)_own = A_B - A_V of the star itself (Bessell B, V).

Run with python -I; paths passed in.
"""
import sys
import os
import glob
import numpy as np
from scipy.interpolate import CubicSpline

DL = sys.argv[1] if len(sys.argv) > 1 else "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/dl"
SPEC = os.path.join(DL, "spectra/castelli_atlas9")
FILT = os.path.join(DL, "filters/svo_fps")


# ---------------------------------------------------------------- extinction laws (A_lam / E_nom)
def ccm_ab(x, optical="ccm"):
    x = np.asarray(x, float)
    a = np.zeros_like(x)
    b = np.zeros_like(x)
    ir = (x >= 0.3) & (x < 1.1)
    a[ir] = 0.574 * x[ir] ** 1.61
    b[ir] = -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x < 3.3)
    y = x[op] - 1.82
    if optical == "ccm":
        ca = [1, 0.17699, -0.50447, -0.02427, 0.72085, 0.01979, -0.77530, 0.32999]
        cb = [0, 1.41338, 2.28305, 1.07233, -5.38434, -0.62251, 5.30260, -2.09002]
    else:  # O'Donnell 1994
        ca = [1, 0.104, -0.609, 0.701, 1.137, -1.718, -0.827, 1.647, -0.505]
        cb = [0, 1.952, 2.908, -3.989, -7.985, 11.102, 5.491, -10.805, 3.347]
    a[op] = sum(c * y ** i for i, c in enumerate(ca))
    b[op] = sum(c * y ** i for i, c in enumerate(cb))
    uv = (x >= 3.3) & (x <= 8.0)
    xu = x[uv]
    fa = np.where(xu >= 5.9, -0.04473 * (xu - 5.9) ** 2 - 0.009779 * (xu - 5.9) ** 3, 0.0)
    fb = np.where(xu >= 5.9, 0.2130 * (xu - 5.9) ** 2 + 0.1207 * (xu - 5.9) ** 3, 0.0)
    a[uv] = 1.752 - 0.316 * xu - 0.104 / ((xu - 4.67) ** 2 + 0.341) + fa
    b[uv] = -3.090 + 1.825 * xu + 1.206 / ((xu - 4.62) ** 2 + 0.263) + fb
    return a, b


def k_ccm(lam_A, rv, optical="ccm"):
    a, b = ccm_ab(1e4 / lam_A, optical)
    return rv * a + b          # A_lam / E(B-V)_nom


def k_f99(lam_A, rv):
    """Fitzpatrick 1999 (PASP 111, 63): natural cubic spline in x through IR/optical anchor points, FM90 UV."""
    x = 1e4 / np.asarray(lam_A, float)
    x0, gam, c3, c4 = 4.596, 0.99, 3.23, 0.41
    c2 = -0.824 + 4.717 / rv
    c1 = 2.030 - 3.007 * c2

    def uv(xx):
        d = xx ** 2 / ((xx ** 2 - x0 ** 2) ** 2 + (xx * gam) ** 2)
        f = np.where(xx >= 5.9, 0.5392 * (xx - 5.9) ** 2 + 0.05644 * (xx - 5.9) ** 3, 0.0)
        return c1 + c2 * xx + c3 * d + c4 * f + rv

    xk = np.array([0.0, 1e4 / 26500, 1e4 / 12200, 1e4 / 6000, 1e4 / 5470, 1e4 / 4670, 1e4 / 4110, 1e4 / 2700, 1e4 / 2600])
    yk = np.array([0.0, 0.26469 * rv / 3.1, 0.82925 * rv / 3.1,
                   -0.422809 + 1.00270 * rv + 2.13572e-4 * rv ** 2,
                   -5.13540e-2 + 1.00216 * rv - 7.35778e-5 * rv ** 2,
                   0.700127 + 1.00184 * rv - 3.32598e-5 * rv ** 2,
                   1.19456 + 1.01707 * rv - 5.46959e-3 * rv ** 2 + 7.97809e-4 * rv ** 3 - 4.45636e-5 * rv ** 4,
                   0, 0])
    yk[7:] = uv(xk[7:])
    sp = CubicSpline(xk, yk, bc_type="natural")
    out = np.where(x < 1e4 / 2700, sp(x), uv(x))
    return out


LAWS = {"CCM89": lambda l, r: k_ccm(l, r, "ccm"), "O94": lambda l, r: k_ccm(l, r, "o94"), "F99": k_f99}


# ---------------------------------------------------------------- spectra and filters
def read_atlas9(path):
    lam, hnu = [], []
    for line in open(path):
        p = line.split()
        if line.startswith("FLUX") and len(p) >= 6:
            fix = lambda v: float(v if ("E" in v or "-" not in v[1:]) else v[:v.rindex("-")] + "e" + v[v.rindex("-"):])
            lam.append(2.99792458e18 / fix(p[-4]))       # from frequency (Hz) -> A
            hnu.append(fix(p[-3]))                       # H_nu (Eddington flux per Hz)
    lam = np.array(lam)
    hnu = np.array(hnu)
    flam = hnu * 2.998e18 / lam ** 2               # shape only
    return lam, flam


def read_filter(name):
    d = np.loadtxt(os.path.join(FILT, name + ".dat"))
    t = np.clip(d[:, 1], 0, None)
    return d[:, 0], t


FILTERS = {  # name: (svo file, photon?)
    "F606W": ("HST_ACS_WFC.F606W", True), "F814W": ("HST_ACS_WFC.F814W", True),
    "B": ("Generic_Bessell.B", False), "V": ("Generic_Bessell.V", False), "I": ("Generic_Bessell.I", False),
    # Gaia DR2 curves: SVO flags them DetectorType 0 (energy), i.e. integrate int F T dlam; this reproduces CV18 and the
    # photon-type EDR3 curves (validate.out). The *ph variants (lam-weighted) are the wrong-weighting test only.
    "G2": ("GAIA_GAIA2r.G", False), "BP2": ("GAIA_GAIA2r.Gbp", False), "RP2": ("GAIA_GAIA2r.Grp", False),
    "G2ph": ("GAIA_GAIA2r.G", True), "BP2ph": ("GAIA_GAIA2r.Gbp", True), "RP2ph": ("GAIA_GAIA2r.Grp", True),
    "G2p": ("GAIA_GAIA2.G", False), "BP2p": ("GAIA_GAIA2.Gbp", False), "RP2p": ("GAIA_GAIA2.Grp", False),
    "G3": ("GAIA_GAIA3.G", True), "BP3": ("GAIA_GAIA3.Gbp", True), "RP3": ("GAIA_GAIA3.Grp", True),
}

GRID = np.arange(2900.0, 11100.0, 2.0)   # common fine grid (A)
FW = {}
for k, (fn, ph) in FILTERS.items():
    lf, tf = read_filter(fn)
    w = np.interp(GRID, lf, tf, left=0, right=0)
    FW[k] = w * GRID if ph else w


def spec_on_grid(path):
    lam, fl = read_atlas9(path)
    return np.interp(GRID, lam, fl)


def ext_mags(fl, law, rv, ebv, bands):
    kk = LAWS[law](GRID, rv)
    att = 10 ** (-0.4 * kk * ebv)
    return {b: -2.5 * np.log10(np.trapz(fl * att * FW[b], GRID) / np.trapz(fl * FW[b], GRID)) for b in bands}


def spec_file(grid, teff, logg):
    pat = os.path.join(SPEC, grid, f"f{grid[:3]}{'a' if 'a' in grid[3:] else ''}t{int(teff)}g{int(round(logg*10)):02d}*.dat")
    f = glob.glob(pat)
    return f[0] if f else None


GRIDS = {"m25ak2": -2.5, "m20ak2": -2.0, "m15ak2": -1.5, "m10ak2": -1.0, "m05ak2": -0.5, "p00k2": 0.0, "p02k2": 0.2,
         "p05k2": 0.5, "m20k2": -2.0, "m10k2": -1.0}
