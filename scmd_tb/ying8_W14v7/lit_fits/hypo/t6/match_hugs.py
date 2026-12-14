#!/usr/bin/env python3
"""T6: cross-match the HUGS NGC 6809 catalogue (Nardiello et al. 2018, MAST HLSP hugs, meth1; downloaded to
lit_fits/dl/hugs_ngc6809/, untrusted data, run with python -I) to our ACS M55 photometry (inputs/M55/M55.dat).
1. coarse match on RA/Dec (HUGS epoch 2015 vs ACS GCS ~2006): median offset of bright-star nearest neighbours;
2. affine fit our (x, y) -> HUGS (X, Y) from matched bright stars (F606W < 20, |dF606W| < 0.1), iterated;
3. final match within 0.75 HUGS px (30 mas), one-to-one nearest, plus |F606W(ours) - F606W(HUGS)| < 0.2.
Writes t6/m55_hugs_match.csv: our row id, x, y, Vvega, Ivega, matched (0/1), sep_px, dV, memb in PERCENT (-1 = no PM, NaN = no match)."""
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/dl/hugs_ngc6809/hlsp_hugs_hst_wfc3-uvis-acs-wfc_ngc6809_multi_v1_catalog-meth1.txt"
O = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/M55/M55.dat"
OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo/t6/m55_hugs_match.csv"
h = pd.read_csv(H, comment="#", sep=r"\s+", header=None, usecols=[0, 1, 20, 26, 32, 33, 34, 35],
                names=["X", "Y", "F606W", "F814W", "memb", "ra", "dec", "hid"])
o = pd.read_csv(O, sep=r"\s+")
print("HUGS rows", len(h), "with F606W", (h.F606W < 90).sum(), "memb available", (h.memb >= 0).sum(), "| ours", len(o))
hv = h[(h.F606W > 0) & (h.F606W < 90)].reset_index(drop=True)
dec0 = np.deg2rad(o.Dec.median())
def tp(ra, dec):
    return np.column_stack([(ra - o.RA.median()) * np.cos(dec0) * 3.6e6, (dec - o.Dec.median()) * 3.6e6])  # mas
po, ph = tp(o.RA.values, o.Dec.values), tp(hv.ra.values, hv.dec.values)
bo = (o.Vvega < 19).values
bh = (hv.F606W < 19).values
t = cKDTree(ph[bh])
d, j = t.query(po[bo], distance_upper_bound=3000)
ok = np.isfinite(d)
off = np.median(ph[bh][j[ok]] - po[bo][ok], axis=0)
for it in range(3):
    d, j = t.query(po[bo] + off, distance_upper_bound=300 if it else 1000)
    ok = np.isfinite(d)
    off = np.median(ph[bh][j[ok]] - po[bo][ok], axis=0)
print("RA/Dec offset (mas)", off, "bright pairs", ok.sum())
# affine fit ours (x,y) -> HUGS (X,Y)
ib, jb = np.flatnonzero(bo)[ok], np.flatnonzero(bh)[j[ok]]
A = np.column_stack([o.x.values[ib], o.y.values[ib], np.ones(len(ib))])
tgt = hv[["X", "Y"]].values[jb]
good = np.abs(o.Vvega.values[ib] - hv.F606W.values[jb]) < 0.1
th = cKDTree(hv[["X", "Y"]].values)
for it in range(4):
    M, *_ = np.linalg.lstsq(A[good], tgt[good], rcond=None)
    res = A @ M - tgt
    r = np.hypot(*res.T)
    good = (r < (2.0 if it < 2 else 0.5)) & (np.abs(o.Vvega.values[ib] - hv.F606W.values[jb]) < 0.1)
    print(f"affine iter {it}: n {good.sum()}, rms {np.sqrt(np.mean(r[good] ** 2)):.3f} HUGS px")
xy = np.column_stack([o.x.values, o.y.values, np.ones(len(o))]) @ M
d, j = th.query(xy, distance_upper_bound=0.75)
m = np.isfinite(d)
dv = np.full(len(o), np.nan)
dv[m] = o.Vvega.values[m] - hv.F606W.values[j[m]]
m &= np.abs(np.nan_to_num(dv, nan=9)) < 0.2
# one-to-one: keep the nearest when two of ours hit one HUGS star
jj = np.where(m, j, -1)
s = pd.Series(d).where(m)
dup = pd.DataFrame({"j": jj, "d": s}).query("j >= 0")
best = dup.groupby("j").d.idxmin()
keep1 = np.zeros(len(o), bool)
keep1[best.values] = True
m &= keep1
memb = np.full(len(o), np.nan)
memb[m] = hv.memb.values[j[m]]
res = pd.DataFrame({"row": np.arange(len(o)), "id": o.id.values, "x": o.x.values, "y": o.y.values, "v": o.Vvega.values,
                    "i": o.Ivega.values, "matched": m.astype(int), "sep_px": np.where(m, d, np.nan), "dV": np.where(m, dv, np.nan),
                    "memb": memb})
res.to_csv(OUT, index=False)
print("matched", m.sum(), "of", len(o), "; median |dV|", np.nanmedian(np.abs(res.dV[m])), "; median sep", np.median(d[m]))
for lo, hi in ((14, 17), (17, 19), (19, 21), (21, 23)):
    sel = (o.Vvega >= lo) & (o.Vvega < hi)
    mm = sel & m
    print(f"V {lo}-{hi}: ours {sel.sum()}, matched {mm.sum()}, with PM {(mm & (memb >= 0)).sum()}, memb<50% {(mm & (memb >= 0) & (memb < 50)).sum()}, memb<90% {(mm & (memb>=0) & (memb < 90)).sum()}")
