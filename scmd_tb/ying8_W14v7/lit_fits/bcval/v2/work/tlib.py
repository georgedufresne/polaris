"""BCVAL2 library: readers (ACS GCT, Stetson homogeneous, Harris) and the V,I -> ACS F606W-F814W transformations
(Sirianni+2005 synthetic/observed, MIST, MARCS/CV14).  All transformations return the predicted OBSERVED (reddened)
F606W-F814W for a star with observed ground V-I, given its log g, the cluster [Fe/H] and E(B-V).
Downloads are untrusted data: this module only parses numbers from them."""
import os

import numpy as np

V2 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2"
DL = f"{V2}/dl"
MIST_ACS = "/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF"
MIST_UBV = "/dartfs-hpc/scratch/f007058/mist_bc/UBVRIplus_check"
CV14 = f"{DL}/cv14/BCtables/alpha_std"
ISO = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo/t3/out/iso2vcs.10010"  # read-only, logg path

# ----------------------------------------------------------------------------------------------- readers
def harris():
    out = {}
    lines = open(f"{DL}/harris/mwgc.dat", errors="replace").read().splitlines()
    i0 = [i for i, l in enumerate(lines) if "Part II:" in l][0]
    i1 = [i for i, l in enumerate(lines) if "Part III:" in l][0]
    for l in lines[i0:i1]:
        if not l.startswith(" NGC"):
            continue
        name = l[:12].strip().replace(" ", "")
        try:
            feh = float(l[12:18])
        except ValueError:
            feh = np.nan
        try:
            ebv = float(l[22:28])
        except ValueError:
            ebv = np.nan
        out[name] = (feh, ebv)
    return out


def acs_path(ngc):
    """ngc like 'NGC7099' -> GCT file (4-digit number)."""
    n = int(ngc[3:])
    base = f"{DL}/acsggct"
    for d in os.listdir(base):
        if d.split(".")[0] == f"NGC{n:04d}":
            return f"{base}/{d}/final/REAL/NGC{n:04d}R.RDVIQ.cal.adj.zpt"
    return None


ACS_COLS = "id x y V eV VI eVI I eI Vg Ig Nv Ni wV wI xsig ysig othv othi qV qI ra dec".split()


def read_acs(ngc):
    p = acs_path(ngc)
    a = np.loadtxt(p, skiprows=3)
    return {c: a[:, k] for k, c in enumerate(ACS_COLS)}


# ----------------------------------------------------------------------------------------------- Sirianni
ZP606, ZP814 = 26.398, 25.501  # Sirianni VEGAmag ZPs (as Ying's iso2.f); cancel in RGB-TO


def sirianni0(vi, kind="syn"):
    """Intrinsic F606W-F814W from intrinsic V-I (Landolt), exact inversion of Sirianni eq. 12 with TCOL = V-I."""
    x = np.asarray(vi, float)
    if kind == "syn":
        c6 = np.where(x[..., None] >= 0.4, [26.331, 0.340, -0.038], [26.394, 0.153, 0.096])
        c8 = np.where(x[..., None] >= 0.1, [25.496, -0.014, 0.015], [25.489, 0.041, -0.093])
    else:  # observed
        c6 = np.broadcast_to([26.325, 0.236, 0.0], x.shape + (3,))
        c8 = np.broadcast_to([25.495, -0.002, 0.0], x.shape + (3,))
    f606 = -(c6[..., 0] + c6[..., 1] * x + c6[..., 2] * x * x) + ZP606  # F606W - V
    f814 = -(c8[..., 0] + c8[..., 1] * x + c8[..., 2] * x * x) + ZP814  # F814W - I
    return x + f606 - f814


# ----------------------------------------------------------------------------------------------- MIST
_mist = {}


def _mist_tag(feh):
    s = "m" if feh < 0 else "p"
    return f"feh{s}{int(round(abs(feh) * 100)):03d}"


MIST_FEH = np.array([-4.0, -3.5, -3.0, -2.75, -2.5, -2.25, -2.0, -1.75, -1.5, -1.25, -1.0, -0.75, -0.5, -0.25, 0.0])


def _mist_load(feh):
    if feh in _mist:
        return _mist[feh]
    t = _mist_tag(feh)
    out = {}
    for fn, cols in ((f"{MIST_UBV}/{t}.UBVRIplus", ("Bessell_V", "Bessell_I")),
                     (f"{MIST_ACS}/{t}.HST_ACSWF", ("ACS_WFC_F606W", "ACS_WFC_F814W"))):
        hdr = None
        with open(fn) as f:
            for l in f:
                if l.startswith("#") and "Teff" in l and "logg" in l:
                    hdr = l[1:].split()
                    break
        d = np.loadtxt(fn, comments="#")
        ci = [hdr.index(c) for c in cols]
        out[cols] = (d[:, :4], d[:, ci])
    (k1, (p1, b1)), (k2, (p2, b2)) = out.items()
    assert np.allclose(p1, p2)
    T = np.unique(p1[:, 0]); G = np.unique(p1[:, 1]); A = np.unique(p1[:, 3])
    grid = np.full((len(T), len(G), len(A), 4), np.nan)
    it = np.searchsorted(T, p1[:, 0]); ig = np.searchsorted(G, p1[:, 1]); ia = np.searchsorted(A, p1[:, 3])
    grid[it, ig, ia, :2] = b1
    grid[it, ig, ia, 2:] = b2
    _mist[feh] = (np.log10(T), G, A, grid)
    return _mist[feh]


def _interp3(axes, grid, pts):
    from scipy.interpolate import RegularGridInterpolator
    return RegularGridInterpolator(axes, grid, bounds_error=False, fill_value=np.nan)(pts)


def mist_colours(logt, logg, feh, av):
    """(V-I, F606W-F814W) from MIST, linear in [Fe/H] between table values. Arrays broadcast."""
    logt, logg, av = np.broadcast_arrays(np.asarray(logt, float), np.asarray(logg, float), np.asarray(av, float))
    j = np.clip(np.searchsorted(MIST_FEH, feh) - 1, 0, len(MIST_FEH) - 2)
    f0, f1 = MIST_FEH[j], MIST_FEH[j + 1]
    w = (feh - f0) / (f1 - f0)
    res = 0
    for ff, ww in ((f0, 1 - w), (f1, w)):
        lt, G, A, grid = _mist_load(ff)
        b = _interp3((lt, G, A), grid, np.stack([logt.ravel(), logg.ravel(), av.ravel()], -1))
        res = res + ww * b
    vi = (res[:, 0] - res[:, 1]).reshape(logt.shape)  # BC_V - BC_I = -(V - I)... careful below
    # BC = Mbol - M  ->  V - I = BC_I - BC_V
    vi = (res[:, 1] - res[:, 0]).reshape(logt.shape)
    acs = (res[:, 3] - res[:, 2]).reshape(logt.shape)
    return vi, acs


# ----------------------------------------------------------------------------------------------- MARCS (CV14)
_cv = {}


def _cv_read(path):
    hdr = os.path.join(os.path.dirname(os.path.dirname(path)), "header.data")
    with open(hdr) as f:
        h = f.readline().split()
        nt, ng, nfe = int(h[0]), int(h[2]), int(h[5])
        te = []
        while len(te) < nt:
            te += [float(x) for x in f.readline().split()]
        g = [float(x) for x in f.readline().split()]
        maxt = [int(x) for x in f.readline().split()]
    fehs, tab = [], np.full((nfe, ng, nt), np.nan)
    with open(path) as f:
        for l in range(nfe):
            line = f.readline()
            fehs.append(float(line.split("=")[1].split()[0]))
            for j in range(ng):
                vals = []
                while len(vals) < maxt[j]:
                    ln = f.readline().rstrip("\n")
                    vals += [float(ln[k:k + 8]) for k in range(0, len(ln), 8) if ln[k:k + 8].strip()]
                tab[l, j, :maxt[j]] = vals
    return np.log10(te), np.array(g), np.array(fehs), tab


def _cv_load(r):
    if r in _cv:
        return _cv[r]
    out = []
    for sub, fn in (("ubvri90", "jc_V"), ("ubvri90", "jc_I"), ("hst_vega", "acs_f606w"), ("hst_vega", "acs_f814w")):
        lt, g, fe, tab = _cv_read(f"{CV14}/{r}/{sub}/{fn}.data")
        out.append(tab)
    _cv[r] = (lt, g, fe, np.stack(out, -1))  # (fe, g, t, 4)
    return _cv[r]


def marcs_colours(logt, logg, feh, ebv):
    """(V-I, F606W-F814W) from CV14 MARCS (alpha_std), linear in [Fe/H], linear in E(B-V) between 0.00 and 0.12."""
    logt, logg, ebv = np.broadcast_arrays(np.asarray(logt, float), np.asarray(logg, float), np.asarray(ebv, float))
    res = []
    for r in ("r00", "r12"):
        lt, g, fe, tab = _cv_load(r)
        pts = np.stack([np.full(logt.size, feh), logg.ravel(), logt.ravel()], -1)
        res.append(_interp3((fe, g, lt), tab, pts))
    w = (ebv.ravel() / 0.12)[:, None]
    b = res[0] * (1 - w) + res[1] * w
    vi = (b[:, 1] - b[:, 0]).reshape(logt.shape)
    acs = (b[:, 3] - b[:, 2]).reshape(logt.shape)
    return vi, acs


# ----------------------------------------------------------------------------------------------- predictions
LT = np.log10(np.linspace(3900, 7600, 371))


def _invert(colfun, vi_obs, logg, feh, red):
    """For each star: find log Teff on the grid where model V-I(Teff, logg) = observed V-I; return model ACS colour.
    Stars are grouped in logg steps of 0.05 for speed."""
    vi_obs = np.asarray(vi_obs, float); logg = np.asarray(logg, float)
    out = np.full(vi_obs.shape, np.nan)
    gq = np.round(logg / 0.05) * 0.05
    for gv in np.unique(gq[np.isfinite(gq)]):
        k = gq == gv
        vi, acs = colfun(LT, np.full(LT.shape, gv), feh, red)
        ok = np.isfinite(vi) & np.isfinite(acs)
        o = np.argsort(vi[ok])
        out[k] = np.interp(vi_obs[k], vi[ok][o], acs[ok][o], left=np.nan, right=np.nan)
    return out


def ebv_to_av(ebv):
    return 3.1 * ebv


def pred_mist(vi_obs, logg, feh, ebv):
    return _invert(mist_colours, vi_obs, logg, feh, ebv_to_av(ebv))


def pred_marcs(vi_obs, logg, feh, ebv):
    return _invert(marcs_colours, vi_obs, logg, feh, ebv)


def mist_reddening(vi_obs, logg, feh, ebv):
    """E(V-I) and E(F606W-F814W) of a star of observed V-I (MIST SEDs) -> used to deredden for Sirianni."""
    vi_obs = np.asarray(vi_obs, float); logg = np.asarray(logg, float)
    evi = np.full(vi_obs.shape, np.nan); eacs = evi.copy()
    gq = np.round(logg / 0.05) * 0.05
    for gv in np.unique(gq[np.isfinite(gq)]):
        k = gq == gv
        g = np.full(LT.shape, gv)
        vr, ar = mist_colours(LT, g, feh, ebv_to_av(ebv))
        v0, a0 = mist_colours(LT, g, feh, 0.0)
        ok = np.isfinite(vr) & np.isfinite(v0)
        o = np.argsort(vr[ok])
        evi[k] = np.interp(vi_obs[k], vr[ok][o], (vr - v0)[ok][o])
        eacs[k] = np.interp(vi_obs[k], vr[ok][o], (ar - a0)[ok][o])
    return evi, eacs


def pred_sirianni(vi_obs, logg, feh, ebv, kind="syn"):
    evi, eacs = mist_reddening(vi_obs, logg, feh, ebv)
    return sirianni0(np.asarray(vi_obs) - evi, kind) + eacs


# ----------------------------------------------------------------------------------------------- logg path
def iso_path(age=12000.0):
    """(dM606 from TO, d(606-814) from TO, logg, branch) along a 12 Gyr [Fe/H]=-2.34 isochrone from Ying's iso code
    (V&C colours; only used to assign log g to stars by CMD position)."""
    blocks, cur = [], None
    for l in open(ISO):
        if l.startswith("#NPTS"):
            continue
        if l.startswith("#") and "AGE" not in l:
            if "EEP" in l:
                continue
            s = l[1:].split()
            cur = {"age": float(s[3]), "rows": []}
            blocks.append(cur)
            continue
        if l.strip() and cur is not None and not l.startswith("#"):
            s = l.replace("*", " ").split()
            cur["rows"].append([float(x) for x in s])
    b = min(blocks, key=lambda q: abs(q["age"] - age))
    r = np.array(b["rows"])
    logg, m606, c = r[:, 2], r[:, 10], r[:, 11]
    ito = np.argmin(c[: np.argmax(logg < 3.0)] if np.any(logg < 3.0) else c)
    return m606 - m606[ito], c - c[ito], logg, (np.arange(len(r)) > ito).astype(int)


def assign_logg(dm, dc, path=None, cscale=5.0):
    """Nearest isochrone point in (dF606W, cscale * d(606-814)) relative to the observed TO."""
    from scipy.spatial import cKDTree
    pm, pc, pg, _ = path if path is not None else iso_path()
    t = cKDTree(np.c_[pm, cscale * pc])
    _, i = t.query(np.c_[dm, cscale * dc])
    return pg[i]
