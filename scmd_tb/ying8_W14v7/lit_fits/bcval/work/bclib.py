"""BCVAL: colour-Teff-log g tables of four transformations on one footing.
Each source returns colours for arrays (teff, logg) at a given metallicity:
  acs = F606W - F814W (ACS/WFC, Vega), vi = V - I_C (Johnson-Cousins), vk = V - Ks where available.
Sources
  MIST    /dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF/fehmXXX.HST_ACSWF (production tables, Av=0) and
          .../UBVRIplus_check/fehmXXX.UBVRIplus (Bessell V, I, 2MASS Ks). Linear in (Teff, log g) like production
          BCTable (Delaunay-linear on the same 250 K x 0.5 dex grid); linear in [Fe/H] between table files.
  VC      V&C (2003) via Ying's iso2.f BVRI subroutine (work/vcvi, run on work/vc_feh<FEHA>.txt; FEHA = [Fe/H] + 0.5[a/Fe]
          as his code passes it) + his Sirianni (2005) synthetic V,I -> ACS functions. Grid log Teff 0.0025 x log g 0.05.
  PHX     Dartmouth PHOENIX (Catherine/dsep3/iso/phx, Z<feh>a<afe>.HST_ACSWF / .STD_2MASS), linear in (Teff, log g),
          linear in [Fe/H] between -2.0 and -2.5 etc., fixed [a/Fe] table.
  MARCS   Casagrande & VandenBerg 2014 tables (dl/cv14x/BCtables/alpha_<p04|p00|std>/r00), linear in (Teff, log g, [Fe/H]).
All BC sign conventions are converted to colours; colour = BC_red - BC_blue for BC = Mbol - M (MIST, MARCS)."""
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator

MIST_ACS = "/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF"
MIST_UBV = "/dartfs-hpc/scratch/f007058/mist_bc/UBVRIplus_check"
PHX = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/dsep3/iso/phx"
HERE = os.path.dirname(os.path.abspath(__file__))
CV14 = os.path.join(HERE, "..", "dl", "cv14x", "BCtables")


def _mist_file(path, cols_wanted):
    cols, rows = None, []
    for line in open(path):
        if line.startswith("#"):
            if "Teff" in line and "logg" in line:
                cols = line[1:].split()
            continue
        if line.strip():
            rows.append([float(x) for x in line.split()])
    d = np.array(rows)
    k = (d[:, cols.index("Av")] == 0.0)
    d = d[k]
    T = np.unique(d[:, 0]); G = np.unique(d[:, 1])
    out = {}
    for c in cols_wanted:
        v = np.full((len(T), len(G)), np.nan)
        it = np.searchsorted(T, d[:, 0]); ig = np.searchsorted(G, d[:, 1])
        v[it, ig] = d[:, cols.index(c)]
        out[c] = v
    return T, G, out


def _tag(feh):
    return ("fehm" if feh < 0 else "fehp") + f"{abs(feh) * 100:03.0f}"


class Mist:
    FEHS = [-4.0, -3.5, -3.0, -2.75, -2.5, -2.25, -2.0, -1.75, -1.5, -1.25, -1.0, -0.75, -0.5, -0.25, 0.0]

    def __init__(self):
        self.cache = {}

    def _load(self, feh):
        if feh not in self.cache:
            T, G, a = _mist_file(f"{MIST_ACS}/{_tag(feh)}.HST_ACSWF", ["ACS_WFC_F606W", "ACS_WFC_F814W"])
            T2, G2, b = _mist_file(f"{MIST_UBV}/{_tag(feh)}.UBVRIplus", ["Bessell_V", "Bessell_I", "2MASS_Ks"])
            assert np.allclose(T, T2) and np.allclose(G, G2)
            # BC = Mbol - M -> colour X - Y = BC_Y - BC_X
            f = {"acs": a["ACS_WFC_F814W"] - a["ACS_WFC_F606W"], "vi": b["Bessell_I"] - b["Bessell_V"],
                 "vk": b["2MASS_Ks"] - b["Bessell_V"], "bcv": b["Bessell_V"], "bc606": a["ACS_WFC_F606W"]}
            self.cache[feh] = {k: RegularGridInterpolator((np.log10(T), G), v, bounds_error=False) for k, v in f.items()}
        return self.cache[feh]

    def __call__(self, teff, logg, feh, what="acs"):
        teff, logg = np.broadcast_arrays(np.atleast_1d(teff).astype(float), np.atleast_1d(logg).astype(float))
        p = np.column_stack([np.log10(teff).ravel(), logg.ravel()])
        if feh in self.FEHS:
            return self._load(feh)[what](p).reshape(teff.shape)
        lo = max(f for f in self.FEHS if f < feh); hi = min(f for f in self.FEHS if f > feh)
        w = (feh - lo) / (hi - lo)
        return ((1 - w) * self._load(lo)[what](p) + w * self._load(hi)[what](p)).reshape(teff.shape)


class VC:
    """V&C + Sirianni from work/vc_feh<FEHA>.txt (fixed-width F8.5,F8.3,4F11.5: logT, g, V-I, BCV, F606W-F814W, BC606)."""

    def __init__(self, feha):
        fn = os.path.join(HERE, f"vc_feh{feha:.2f}.txt")
        rows = []
        for line in open(fn):
            if "reading" in line or not line.strip():
                continue
            w = [line[0:8], line[8:16], line[16:27], line[27:38], line[38:49], line[49:60]]
            rows.append([float(x) for x in w])
        d = np.array(rows)
        bad = np.abs(d[:, 2]) > 50
        d[bad, 2:] = np.nan
        tl = np.unique(np.round(d[:, 0], 5)); g = np.unique(np.round(d[:, 1], 3))
        self.grid = {}
        for j, k in ((2, "vi"), (3, "bcv"), (4, "acs"), (5, "bc606")):
            self.grid[k] = RegularGridInterpolator((tl, g), d[:, j].reshape(len(tl), len(g)), bounds_error=False)
        self.feha = feha

    def __call__(self, teff, logg, what="acs"):
        teff, logg = np.broadcast_arrays(np.atleast_1d(teff).astype(float), np.atleast_1d(logg).astype(float))
        return self.grid[what](np.column_stack([np.log10(teff).ravel(), logg.ravel()])).reshape(teff.shape)


def _phx_file(path):
    d = np.loadtxt(path, comments="#")
    T = np.unique(d[:, 0]); G = np.unique(d[:, 1])
    v = np.full((len(T), len(G), d.shape[1] - 3), np.nan)
    v[np.searchsorted(T, d[:, 0]), np.searchsorted(G, d[:, 1])] = d[:, 3:]
    return T, G, v


class Phx:
    FEH = {-2.5: "m2d5", -2.0: "m2d0", -1.5: "m1d5", -1.0: "m1d0", -0.5: "m0d5", 0.0: "p0d0"}
    AFE = {-0.2: "am2", 0.0: "ap0", 0.2: "ap2", 0.4: "ap4", 0.6: "ap6", 0.8: "ap8"}

    def __init__(self):
        self.cache = {}

    def _load(self, feh, afe):
        key = (feh, afe)
        if key not in self.cache:
            T, G, a = _phx_file(f"{PHX}/Z{self.FEH[feh]}{self.AFE[afe]}.HST_ACSWF")   # BCv, V-F435W..V-F850LP
            T2, G2, b = _phx_file(f"{PHX}/Z{self.FEH[feh]}{self.AFE[afe]}.STD_2MASS")  # BCv, U-B, B-V, V-R, V-I, V-J, V-H, V-Ks
            assert np.allclose(T, T2) and np.allclose(G, G2)
            f = {"acs": a[:, :, 7] - a[:, :, 4], "vi": b[:, :, 4], "vk": b[:, :, 7], "bcv": a[:, :, 0]}
            self.cache[key] = {k: RegularGridInterpolator((np.log10(T), G), v, bounds_error=False) for k, v in f.items()}
        return self.cache[key]

    def __call__(self, teff, logg, feh, afe=0.4, what="acs"):
        teff, logg = np.broadcast_arrays(np.atleast_1d(teff).astype(float), np.atleast_1d(logg).astype(float))
        p = np.column_stack([np.log10(teff).ravel(), logg.ravel()])
        fs = sorted(self.FEH)
        if feh in fs:
            return self._load(feh, afe)[what](p).reshape(teff.shape)
        lo = max(f for f in fs if f < feh); hi = min(f for f in fs if f > feh)
        w = (feh - lo) / (hi - lo)
        return ((1 - w) * self._load(lo, afe)[what](p) + w * self._load(hi, afe)[what](p)).reshape(teff.shape)


def _cv14_file(path, header):
    h = open(header).read().split()
    nT, nG = int(h[0]), int(h[2])
    i = h.index("E(B-V)") + 3
    T = np.array([float(x) for x in h[i:i + nT]]); i += nT
    G = np.array([float(x) for x in h[i:i + nG]]); i += nG
    cnt = [int(x) for x in h[i:i + nG]]
    blocks, fehs, afes = [], [], []
    txt = open(path).read().split("[Fe/H] =")[1:]
    for b in txt:
        lines = b.split("\n")
        hdr = lines[0].split()
        fehs.append(float(hdr[0])); afes.append(float(hdr[3]))
        nums = np.array(" ".join(lines[1:]).split(), float)
        v = np.full((nT, nG), np.nan); k = 0
        for j, n in enumerate(cnt):
            v[:n, j] = nums[k:k + n]; k += n
        assert k == len(nums), (path, k, len(nums))
        blocks.append(v)
    return T, G, np.array(fehs), np.array(afes), np.array(blocks)


class Marcs:
    """CV14 MARCS: alpha in {'p04', 'p00', 'std'}; BC = Mbol - M."""

    def __init__(self, alpha="p04"):
        base = f"{CV14}/alpha_{alpha}/r00"
        hdr = f"{base}/header.data"
        files = {"F606W": "hst_vega/acs_f606w.data", "F814W": "hst_vega/acs_f814w.data", "V": "ubvri90/jc_V.data",
                 "I": "ubvri90/jc_I.data", "K": "2mass/2mass_K.data"}
        bc = {}
        for k, f in files.items():
            T, G, fe, af, v = _cv14_file(f"{base}/{f}", hdr)
            bc[k] = v
        self.fe, self.af = fe, af
        col = {"acs": bc["F814W"] - bc["F606W"], "vi": bc["I"] - bc["V"], "vk": bc["K"] - bc["V"], "bcv": bc["V"]}
        self.interp = {k: RegularGridInterpolator((fe, np.log10(T), G), v, bounds_error=False) for k, v in col.items()}

    def __call__(self, teff, logg, feh, what="acs"):
        teff, logg = np.broadcast_arrays(np.atleast_1d(teff).astype(float), np.atleast_1d(logg).astype(float))
        p = np.column_stack([np.full(teff.size, feh), np.log10(teff).ravel(), logg.ravel()])
        return self.interp[what](p).reshape(teff.shape)


def sirianni_synth(vi):
    """Ying's iso2.f f606w_acs - f814w_acs for V-I (Sirianni 2005 Table 22 synthetic, with the 26.398/25.501 Vega ZPs)."""
    vi = np.asarray(vi, float)
    f6 = np.where(vi >= 0.4, -26.331 + 26.398 - 0.340 * vi + 0.038 * vi ** 2, -26.394 + 26.398 - 0.153 * vi - 0.096 * vi ** 2)
    f8 = np.where(vi >= 0.1, -25.496 + 25.501 + 0.014 * vi - 0.015 * vi ** 2, -25.489 + 25.501 - 0.041 * vi + 0.093 * vi ** 2)
    return vi + f6 - f8
