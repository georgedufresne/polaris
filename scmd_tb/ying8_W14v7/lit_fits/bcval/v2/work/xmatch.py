"""BCVAL2 step 3: cross-match ACS GCT and Stetson homogeneous V,I for one cluster; per-star table with isolation,
region (TO/MS/RGB from the ACS CMD), log g, and the four predicted ACS colours.
usage: python -I xmatch.py NGC7099 [NGC...]   -> v2/work/stars/<NGC>.csv, v2/work/stars/<NGC>.json"""
import json
import sys
import time

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import tlib

OUT = f"{tlib.V2}/work/stars"
FWHM = 1.5  # arcsec, assumed ground seeing for the blend estimate (conservative)


def read_acs(ngc):
    d = pd.read_csv(tlib.acs_path(ngc), sep=r"\s+", skiprows=3, header=None, names=tlib.ACS_COLS)
    d["C"] = d.V - d.I  # F606W-F814W (VIvega column is the same up to rounding)
    return d


def read_st(ngc):
    n = int(ngc[3:])
    d = pd.read_csv(f"{tlib.DL}/stetson/NGC{n}.dat.gz", sep=r"\s+", skiprows=1, header=None, on_bad_lines="skip",
                    dtype={25: str})
    if d.shape[1] < 28:
        raise ValueError("unexpected Stetson format")
    names = "id x y U eU NU B eB NB V eV NV R eR NR I eI NI chi sharp vary wt rh rm rs dd dm ds".split()
    d = d.iloc[:, :28]
    d.columns = names
    sgn = np.where(d.dd.astype(str).str.strip().str.startswith("-"), -1.0, 1.0)
    for c in names[1:]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["ra"] = (d.rh + d.rm / 60 + d.rs / 3600) * 15
    d["dec"] = sgn * (np.abs(d.dd) + d.dm / 60 + d.ds / 3600)
    return d


def tangent(ra, dec, ra0, dec0):
    x = (ra - ra0) * np.cos(np.radians(dec0)) * 3600
    y = (dec - dec0) * 3600
    return x, y


def fiducial(m, c, lo, hi, step=0.1):
    bins = np.arange(lo, hi + step, step)
    mid, med, sig = [], [], []
    for a, b in zip(bins[:-1], bins[1:]):
        k = (m >= a) & (m < b)
        if k.sum() < 8:
            continue
        cc = c[k]
        for _ in range(4):
            md = np.median(cc); s = 1.4826 * np.median(np.abs(cc - md))
            cc = cc[np.abs(cc - md) < max(3 * s, 0.01)]
        mid.append(0.5 * (a + b)); med.append(np.median(cc)); sig.append(1.4826 * np.median(np.abs(cc - np.median(cc))))
    return np.array(mid), np.array(med), np.array(sig)


def run(ngc):
    t0 = time.time()
    feh, ebv = tlib.harris()[ngc]
    A = read_acs(ngc)
    S = read_st(ngc)
    ra0, dec0 = np.median(A.ra), np.median(A.dec)
    A["X"], A["Y"] = tangent(A.ra, A.dec, ra0, dec0)
    S["X"], S["Y"] = tangent(S.ra, S.dec, ra0, dec0)
    good_acs = (A.eV < 0.05) & (A.eI < 0.05) & (A.V < 30)
    # --- ACS CMD landmarks: TO = bluest point of the fiducial around the TO; SGB = TO colour + 0.05 on the bright side
    g = A[good_acs & (A.qV < 0.1) & (A.qI < 0.1)]
    mid, med, sig = fiducial(g.V.values, g.C.values, g.V.min() + 1, min(g.V.max() - 1, 27), 0.1)
    # rough TO: bluest smoothed fiducial point among well-populated magnitude bins (excludes HB/BSS, which are few)
    cnt = np.array([((g.V >= x - 0.05) & (g.V < x + 0.05)).sum() for x in mid])
    sm = np.convolve(med, np.ones(5) / 5, mode="same")
    use = (cnt >= max(50, 0.1 * cnt.max())) & (np.arange(len(sm)) >= 2) & (np.arange(len(sm)) < len(sm) - 2)
    ito = np.where(use)[0][np.argmin(sm[use])]
    # refine TO with a finer fiducial
    m2, c2, s2 = fiducial(g.V.values, g.C.values, mid[ito] - 1.2, mid[ito] + 1.2, 0.05)
    c2s = np.convolve(c2, np.ones(5) / 5, mode="same")
    j = np.argmin(c2s[2:-2]) + 2
    mTO, cTO = m2[j], c2s[j]
    # SGB: brighter than TO, first magnitude where fiducial (colour vs mag on bright side) reaches cTO + 0.05
    mb, cb, sb = fiducial(g.V.values, g.C.values, mTO - 3.5, mTO, 0.05)
    k = np.where((mb < mTO - 0.1) & (cb > cTO + 0.05))[0]
    mSGB = mb[k].max() if len(k) else mTO - 0.5
    # --- match
    st = S[(S.V < 90) & (S.I < 90) & (S.eV < 9) & (S.eI < 9)].copy()
    inside = (st.X > A.X.min() - 5) & (st.X < A.X.max() + 5) & (st.Y > A.Y.min() - 5) & (st.Y < A.Y.max() + 5)
    st = st[inside]
    ta = cKDTree(np.c_[A.X, A.Y])
    br = st[st.V < mTO - 0.5 + 0.1]  # bright stars for the offset (V ~ F606W+0.1)
    d, i = ta.query(np.c_[br.X, br.Y], distance_upper_bound=2.0)
    ok = np.isfinite(d) & (np.abs(br.V.values - A.V.values[np.minimum(i, len(A) - 1)] - 0.1) < 0.4)
    dx = np.median(A.X.values[i[ok]] - br.X.values[ok]); dy = np.median(A.Y.values[i[ok]] - br.Y.values[ok])
    st["X"] += dx; st["Y"] += dy
    d, i = ta.query(np.c_[st.X, st.Y], distance_upper_bound=0.5)
    has = np.isfinite(d)
    st = st[has].copy(); st["dmatch"] = d[has]; st["ia"] = i[has]
    resolved = np.zeros(len(A), bool); resolved[st.ia.values] = True  # ACS stars with a ground counterpart
    # keep the closest ground star per ACS star
    st = st.sort_values("dmatch").drop_duplicates("ia")
    a = A.iloc[st.ia.values].reset_index(drop=True)
    st = st.reset_index(drop=True)
    # --- isolation (blend flux in a ground seeing disc from ACS neighbours, per band)
    sgm = FWHM / 2.355
    nb = ta.query_ball_point(np.c_[a.X, a.Y], r=3 * FWHM)
    R1, R2 = 3.0, 6.0  # sky annulus (arcsec): unresolved light there is removed as sky by the ground photometry
    nb2 = ta.query_ball_point(np.c_[a.X, a.Y], r=R2)
    fVx = np.zeros(len(a)); fIx = np.zeros(len(a))
    fV = np.zeros(len(a)); fI = np.zeros(len(a)); nbright = np.zeros(len(a), int)
    fVu = np.zeros(len(a)); fIu = np.zeros(len(a))
    AV, AI, AX, AY = A.V.values, A.I.values, A.X.values, A.Y.values
    for q, lst in enumerate(nb):
        lst = np.array([x for x in lst if x != st.ia[q]], int)
        if len(lst) == 0:
            continue
        r2 = (AX[lst] - a.X[q]) ** 2 + (AY[lst] - a.Y[q]) ** 2
        w = np.exp(-r2 / (2 * sgm ** 2))
        okv = AV[lst] < 40; oki = AI[lst] < 40
        fV[q] = np.sum(w[okv] * 10 ** (-0.4 * (AV[lst][okv] - a.V[q])))
        fI[q] = np.sum(w[oki] * 10 ** (-0.4 * (AI[lst][oki] - a.I[q])))
        nbright[q] = np.sum((r2 < 4) & (AV[lst] < a.V[q] + 1))
        u = ~resolved[lst]
        fVu[q] = np.sum((w * 10 ** (-0.4 * (AV[lst] - a.V[q])))[okv & u])
        fIu[q] = np.sum((w * 10 ** (-0.4 * (AI[lst] - a.I[q])))[oki & u])
        l2 = np.array([x for x in nb2[q] if x != st.ia[q]], int)
        r2b = (AX[l2] - a.X[q]) ** 2 + (AY[l2] - a.Y[q]) ** 2
        ann = (r2b >= R1 ** 2) & (r2b < R2 ** 2) & ~resolved[l2]
        sky_area = np.pi * (R2 ** 2 - R1 ** 2); psf_vol = 2 * np.pi * sgm ** 2
        bV = np.sum(10 ** (-0.4 * (AV[l2][ann & (AV[l2] < 40)] - a.V[q]))) / sky_area * psf_vol
        bI = np.sum(10 ** (-0.4 * (AI[l2][ann & (AI[l2] < 40)] - a.I[q]))) / sky_area * psf_vol
        fVx[q] = fVu[q] - bV; fIx[q] = fIu[q] - bI
    # footprint edge: distance to the nearest empty 4" cell (cells with no ACS star) in the ACS field
    cs = 4.0
    ix = np.floor((A.X - A.X.min()) / cs).astype(int); iy = np.floor((A.Y - A.Y.min()) / cs).astype(int)
    H = np.zeros((ix.max() + 3, iy.max() + 3), int)
    np.add.at(H, (ix + 1, iy + 1), 1)
    empty = np.argwhere(H == 0)
    ex = (empty[:, 0] - 1 + 0.5) * cs + A.X.min(); ey = (empty[:, 1] - 1 + 0.5) * cs + A.Y.min()
    dedge = cKDTree(np.c_[ex, ey]).query(np.c_[a.X, a.Y])[0]
    # --- regions and log g
    dm = a.V.values - mTO; dc = a.C.values - cTO
    logg = tlib.assign_logg(dm, dc)
    # fiducial colour at each star's magnitude on its branch: MS/TO for V > mSGB, RGB for V < mSGB - 0.3
    mf, cf, sf = fiducial(g.V.values, g.C.values, mSGB - 4.0, mTO + 2.6, 0.1)
    fid = np.interp(a.V, mf, cf); fsg = np.interp(a.V, mf, sf)
    reg = np.full(len(a), "", object)
    V = a.V.values
    reg[(V >= mTO + 1.0) & (V < mTO + 2.0)] = "MS2"
    reg[(V >= mTO + 0.3) & (V < mTO + 1.0)] = "MS1"
    reg[(V >= mTO - 0.4) & (V < mTO + 0.3) & (dc < 0.04)] = "TO"
    reg[(V < mSGB - 0.4) & (V >= mSGB - 1.2) & (dc > 0.06)] = "RGB1"
    reg[(V < mSGB - 1.2) & (V >= mSGB - 2.0) & (dc > 0.06)] = "RGB2"
    reg[(V < mSGB - 2.0) & (V >= mSGB - 3.5) & (dc > 0.06)] = "RGB3"
    onseq = np.abs(a.C.values - fid) < np.maximum(4 * fsg, 0.03)
    # --- predictions
    vi = (st.V - st.I).values
    out = pd.DataFrame(dict(
        ra=a.ra, dec=a.dec, X=a.X, Y=a.Y, R=np.hypot(a.X - np.median(A.X), a.Y - np.median(A.Y)),
        F606W=a.V, F814W=a.I, C=a.C, eV606=a.eV, eI814=a.eI, qV=a.qV, qI=a.qI, othv=a.othv, othi=a.othi,
        wV=a.wV, wI=a.wI, Nv=a.Nv, Ni=a.Ni, Vg=a.Vg, Ig=a.Ig,
        V=st.V, I=st.I, eV=st.eV, eI=st.eI, NV=st.NV, NI=st.NI, chi=st.chi, sharp=st.sharp, vary=st.vary,
        dmatch=st.dmatch, fV=fV, fI=fI, fVu=fVu, fIu=fIu,
        dCa=-2.5 * np.log10(1 + fV) + 2.5 * np.log10(1 + fI), dCu=-2.5 * np.log10(1 + fVu) + 2.5 * np.log10(1 + fIu),
        fVx=fVx, fIx=fIx, dCx=-2.5 * np.log10(1 + np.clip(fVx, -0.5, None)) + 2.5 * np.log10(1 + np.clip(fIx, -0.5, None)), nbright=nbright, dedge=dedge, logg=logg, region=reg, onseq=onseq,
        fidC=fid, VI=vi))
    out["p_sirsyn"] = tlib.pred_sirianni(vi, logg, feh, ebv, "syn")
    out["p_sirobs"] = tlib.pred_sirianni(vi, logg, feh, ebv, "obs")
    out["p_mist"] = tlib.pred_mist(vi, logg, feh, ebv)
    out["p_marcs"] = tlib.pred_marcs(vi, logg, feh, ebv)
    # GCT's own Sirianni-derived ground colour (check of the implementation)
    out["VIg"] = out.Vg - out.Ig
    out.to_csv(f"{OUT}/{ngc}.csv", index=False, float_format="%.5f")
    meta = dict(ngc=ngc, feh=feh, ebv=ebv, mTO=float(mTO), cTO=float(cTO), mSGB=float(mSGB), n_acs=int(len(A)),
                n_st=int(len(S)), n_match=int(len(out)), offset_arcsec=[float(dx), float(dy)],
                n_offset_stars=int(ok.sum()), fwhm_assumed=FWHM, secs=round(time.time() - t0, 1),
                regions={r: int((reg == r).sum()) for r in ["MS2", "MS1", "TO", "RGB1", "RGB2", "RGB3"]})
    json.dump(meta, open(f"{OUT}/{ngc}.json", "w"), indent=1)
    print(json.dumps(meta))


if __name__ == "__main__":
    import os
    os.makedirs(OUT, exist_ok=True)
    for n in sys.argv[1:]:
        try:
            run(n)
        except Exception as e:  # noqa
            print(n, "FAILED", repr(e))
