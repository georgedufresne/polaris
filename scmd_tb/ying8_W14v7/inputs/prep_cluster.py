#!/usr/bin/env python3
"""sCMD inputs of one cluster from the ACS Globular Cluster Treasury files (Anderson et al. 2008; the data of Ying et al.
2025), made the way the M15 inputs were, with the by-eye steps of Ying's notebooks (M15_data_cut.ipynb, M15_AS_test.ipynb)
replaced by reproducible rules:

- raw photometry: final/REAL/<NGC>R.RDVIQ.cal.adj.zpt, copied as <cl>.dat (Martin's M15.dat is this file for NGC 7078);
- artificial stars: final/ARTS/ARTSTAR.LIST (input x, y, F606W, F814W, instrumental) next to the first four columns of
  <NGC>A.XYVIQ (output), as <cl>artstars.csv (rebuilding M15artstars.csv and 47Tucartstars.dat this way is exact);
- AST zero points (VEGAmag - instrumental): median of the calibrated minus the instrumental magnitude of the real stars
  (final/REAL <NGC>R.RDVIQ.cal.adj.zpt minus <NGC>R.XYVIQ, row by row, stars with F606W in the fit window), i.e. the map
  onto the system of the fitted photometry. The same median for the artificial stars' own calibration
  (<NGC>A.XYVIQ.cal.zpt, missing for NGC 5053 and NGC 5466) agrees within 0.003 mag (M15 31.630 / 30.902 vs 31.633 /
  30.905; 47 Tuc 30.595 / 29.711 vs 30.597 / 29.713). Ying matched them by eye (M15 31.638 / 30.910); the M15 and 47 Tuc
  setups used 31.6176 / 30.8912 and 30.5742 / 29.6777 (origin not recorded), 0.012-0.034 below; they only choose which
  artificial stars give a synthetic star its errors;
- short/long exposure boundaries: where the share of stars measured in the long exposures (catalogue flag wV / wI = 1,
  short = 2) reaches 50 % (Ying: by eye on the error-magnitude plot, M15 17.5 / 16.65; a "largest error drop" rule
  failed there because the two exposures' error tracks overlap over 17.4-18.0);
- turnoff and subgiant point: a ridge traced (ridge.Tracer, the M15/47 Tuc ridge settings) through the raw photometry
  around the turnoff; MSTO = the bluest ridge point, SGB = the ridge point 0.05 mag redder than the MSTO on the bright side
  (Ying's definition; her M15 values 19.05, 0.488 -> 18.64);
- fiducial line: that ridge from SGB - 3.3 to SGB + 3.3 (the generator's range is SGB +/- 3), as fiducial_lines.csv (vi, v),
  used for the radial distribution's loose band (radial_source = "raw").
Writes inputs/<cl>/ and prints / saves prep.json with every derived number, plus prep.png.
    prep_cluster.py CLUSTER NGCDIR NGCID    e.g. prep_cluster.py M30 NGC7099.M30 NGC7099
    prep_cluster.py --check-m15 / --check-47tuc  (rules against the existing inputs)"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.ridge import Tracer   # noqa: E402

H = os.path.dirname(os.path.abspath(__file__))
ACS = f"{H}/acs"
WARP = (0.04, ((0.055, -0.05), (0.095, -0.15), (0.135, -0.30), (0.19, -0.45)), -0.5)   # M15 / 47 Tuc setup
COLS = ["id", "x", "y", "Vvega", "err", "VIvega", "err.1", "Ivega", "err.2", "Vground", "Iground", "Nv", "Ni", "wV",
        "wI", "xsig", "ysig", "othv", "othi", "qfitV", "qfitI", "RA", "Dec"]


def read_raw(path):
    d = pd.read_csv(path, sep=r"\s+", skiprows=3, header=None)
    d.columns = COLS[:d.shape[1]]
    return d


def read_ast(arts, ngc):
    inp = np.loadtxt(f"{arts}/ARTSTAR.LIST", comments="#", usecols=(0, 1, 2, 3))
    out = np.loadtxt(f"{arts}/{ngc}A.XYVIQ", usecols=(0, 1, 2, 3))
    if len(out) != len(inp):
        # NGC 6362: the output lists stars 1-71000 only (column 19 = input number, contiguous), i.e. the run stopped
        # there; the stars never inserted are dropped, not counted as lost
        ids = np.loadtxt(f"{arts}/{ngc}A.XYVIQ", usecols=(18,), dtype=int)
        assert np.array_equal(ids, np.arange(1, len(out) + 1)), "AST output is not the first n inputs"
        print(f"{ngc}: AST output has {len(out)} of {len(inp)} inputs (1-{len(out)}); using those", flush=True)
        inp = inp[:len(out)]
    a = pd.DataFrame(np.column_stack([inp, out]), columns=["InputX", "InputY", "InputF606W", "InputF814W", "OutputX",
                                                            "OutputY", "OutputF606W", "OutputF814W"])
    return a


def real_zero_points(raw, xyviq, lo, hi):
    x = np.loadtxt(xyviq, usecols=(0, 1, 2, 3))
    c = raw[["x", "y", "Vvega", "Ivega"]].values
    assert len(x) == len(c) and np.allclose(x[:, :2], c[:, :2], atol=2e-3), "R.XYVIQ and RDVIQ rows do not match"
    m = (c[:, 2] > lo) & (c[:, 2] < hi) & (x[:, 2] < 0) & (x[:, 3] < 0)
    return float(np.median(c[m, 2] - x[m, 2])), float(np.median(c[m, 3] - x[m, 3])), int(m.sum())


def ast_zero_points(a, cal, lo, hi):
    rec = ((np.hypot(a.InputX - a.OutputX, a.InputY - a.OutputY) < 0.5) & ((a.InputF606W - a.OutputF606W).abs() < 0.75)
           & ((a.InputF814W - a.OutputF814W).abs() < 0.75)).values
    m = rec & (cal[:, 0] > lo) & (cal[:, 0] < hi)
    return float(np.median(cal[m, 0] - a.OutputF606W.values[m])), float(np.median(cal[m, 1] - a.OutputF814W.values[m])), int(m.sum())


def short_long(mag, w, lo, hi, nwin=41):
    """The magnitude in [lo, hi] where the share of stars measured in the long exposures (catalogue flag wV / wI = 1;
    2 = short) first reaches 50 %, as a running mean over ``nwin`` stars in magnitude order (the sparse clusters have a few
    stars per 0.1 mag there); returns (mag, long share of the next ``nwin`` stars fainter) as a check that the long
    exposures do take over."""
    ok = np.isfinite(mag) & np.isin(w, (1, 2)) & (mag > lo) & (mag < hi)
    o = np.argsort(mag[ok])
    m, lng = mag[ok][o], (w[ok][o] == 1).astype(float)
    if len(m) < 2 * nwin:
        return float("nan"), float("nan")
    run = np.convolve(lng, np.ones(nwin) / nwin, mode="valid")          # run[k]: stars k .. k + nwin - 1
    mid = m[nwin // 2: nwin // 2 + len(run)]
    k = np.flatnonzero((run[:-1] < 0.5) & (run[1:] >= 0.5))
    if not len(k):
        return float("nan"), float("nan")
    j = k[0] + 1
    return float(round(mid[j], 2)), float(lng[j + nwin // 2: j + nwin // 2 + nwin].mean())


def rough_turnoff(vi, v, step=0.1, min_n=15):
    """Walk up the main sequence from its most populated 0.1-mag bin, taking each bin's median colour; the turnoff is the
    bluest bin before the colour has risen by 0.02 for two bins in a row (so the walk stops at the turnoff and never
    reaches the blue stragglers or the horizontal branch)."""
    edges = np.arange(np.floor(v.min()), np.ceil(v.max()) + step, step)
    k = np.digitize(v, edges)
    n = np.bincount(k, minlength=len(edges) + 1)
    b = int(np.argmax(n[1:len(edges)])) + 1
    best_c, best_b, rising = np.inf, b, 0
    while b >= 1 and n[b] >= min_n:
        c = float(np.median(vi[k == b]))
        if c < best_c:
            best_c, best_b, rising = c, b, 0
        elif c > best_c + 0.02:
            rising += 1
            if rising >= 2:
                break
        b -= 1
    return best_c, float(0.5 * (edges[best_b - 1] + edges[best_b]))


def trace(vi, v, cbox, vbox, smoothing=5e-5):
    m = (vi > cbox[0]) & (vi < cbox[1]) & (v > vbox[0]) & (v < vbox[1])
    r = Tracer(warp=WARP, warp_from_turnoff=True, smoothing=smoothing)(vi[m], v[m])
    return r[(r[:, 1] > vbox[0] + 0.15) & (r[:, 1] < vbox[1] - 0.15)], int(m.sum())


def turnoff_sgb(vi, v):
    c0, m0 = rough_turnoff(vi, v)
    r, _ = trace(vi, v, (c0 - 0.2, c0 + 0.45), (m0 - 1.3, m0 + 1.3))
    i = int(np.argmin(r[:, 0]))
    c_to, v_to = r[i]
    br = r[r[:, 1] < v_to]                            # brighter than the turnoff
    o = np.argsort(-br[:, 1])                         # from the turnoff upwards
    br = br[o]
    j = int(np.argmax(br[:, 0] >= c_to + 0.05))
    # linear interpolation between the two ridge points that bracket MSTO colour + 0.05
    if j > 0:
        (c1, v1), (c2, v2) = br[j - 1], br[j]
        v_sgb = v1 + (c_to + 0.05 - c1) * (v2 - v1) / (c2 - c1)
    else:
        v_sgb = br[j, 1]
    return dict(rough_turnoff=(c0, m0), msto_vi=float(c_to), msto_v=float(v_to), sgb_vi=float(c_to + 0.05),
                sgb_v=float(round(v_sgb, 2)), sgb_v_exact=float(v_sgb))


def fiducial(vi, v, to_vi, sgb_v):
    r, n = trace(vi, v, (to_vi - 0.25, to_vi + 0.8), (sgb_v - 3.6, sgb_v + 3.6))
    r = r[(r[:, 1] >= sgb_v - 3.3) & (r[:, 1] <= sgb_v + 3.3)]
    # NGC 6362: at the top the trace runs along the red horizontal branch (V 15.2 = SGB - 3.0). Above SGB - 1 the RGB is
    # steep, so stop the fiducial at the first step flatter than |d colour / d V| = 1.5 (the HB); np.interp clamps beyond.
    o = np.argsort(-r[:, 1])                          # faint -> bright
    r = r[o]
    dc, dv = np.diff(r[:, 0]), -np.diff(r[:, 1])
    flat = np.flatnonzero((r[1:, 1] < sgb_v - 1.0) & (np.abs(dc) > 1.5 * np.maximum(dv, 1e-6)))
    if len(flat):
        r = r[:flat[0] + 1]
    return pd.DataFrame({"vi": r[:, 0], "v": r[:, 1]}).sort_values("v").reset_index(drop=True), n


def derive(raw, xyviq, arts, ngc):
    d = read_raw(raw)
    v, vi, i = d.Vvega.values, d.VIvega.values, d.Ivega.values
    ok = (v < 30) & (i < 30) & np.isfinite(vi)
    t = turnoff_sgb(vi[ok], v[ok])
    sgb = t["sgb_v"]
    slv = short_long(v[ok], d["wV"].values[ok], sgb - 3.5, sgb + 0.5)
    sli = short_long(i[ok], d["wI"].values[ok], sgb - 3.5 - t["sgb_vi"], sgb + 0.5 - t["sgb_vi"])
    a = read_ast(arts, ngc)
    zv, zi, nz = real_zero_points(d, xyviq, sgb - 2, sgb + 2)
    return d, ok, t, slv, sli, a, (zv, zi, nz)


def plot(path, d, ok, t, fid, title, slv, sli, ying_fid=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    v, vi = d.Vvega.values[ok], d.VIvega.values[ok]
    s = t["sgb_v"]
    fig, ax = plt.subplots(1, 3, figsize=(17, 7))
    m = (v > s - 3.5) & (v < s + 3.5)
    for a in ax[:2]:
        a.scatter(vi[m], v[m], s=0.1, c="0.4", alpha=0.3, linewidths=0, rasterized=True)
        a.plot(fid.vi, fid.v, "r-", lw=1, label="traced fiducial")
        if ying_fid is not None:
            a.plot(ying_fid.vi, ying_fid.v, "c--", lw=1, label="Ying's fiducial")
        a.plot(t["msto_vi"], t["msto_v"], "bo", ms=4, label=f"MSTO {t['msto_v']:.2f}, {t['msto_vi']:.3f}")
        a.plot(t["sgb_vi"], s, "gs", ms=4, label=f"SGB {s:.2f}")
        a.invert_yaxis()
    ax[0].set_xlim(t["msto_vi"] - 0.4, t["msto_vi"] + 1.0); ax[0].set_ylim(s + 3.5, s - 3.5)
    ax[1].set_xlim(t["msto_vi"] - 0.12, t["msto_vi"] + 0.35); ax[1].set_ylim(s + 1.0, s - 0.8)
    ax[0].legend(fontsize=8, markerscale=3); ax[0].set_title(title)
    for c, e, lab, sl in (("Vvega", "err", "F606W", slv), ("Ivega", "err.2", "F814W", sli)):
        mm = ok & (d[c] > sl[0] - 1.5) & (d[c] < sl[0] + 1.5)
        ax[2].scatter(d[c][mm], d[e][mm], s=0.2, alpha=0.3, linewidths=0, label=f"{lab}: short/long {sl[0]:.2f}",
                      rasterized=True)
        ax[2].axvline(sl[0], ls="--", c="k", lw=0.8)
    ax[2].set_ylim(0, 0.012); ax[2].set_xlabel("mag"); ax[2].set_ylabel("err"); ax[2].legend(fontsize=8, markerscale=10)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


def check(name):
    F = "/dartfs-hpc/scratch/f007058/Files_from_Martin"
    if name == "m15":
        raw, ngcdir, ngc, ref = f"{ACS}/NGC7078.M15/final/REAL/NGC7078R.RDVIQ.cal.adj.zpt", "NGC7078.M15", "NGC7078", dict(sgb_v=18.64, msto_v=19.05,
                                                                                          msto_vi=0.488, slv=17.5, sli=16.65)
        yf = pd.read_csv(f"{F}/M15_data/fiducial_lines.csv")
    else:
        raw, ngcdir, ngc, ref = f"{ACS}/NGC0104.47T/final/REAL/NGC0104R.RDVIQ.cal.adj.zpt", "NGC0104.47T", "NGC0104", dict(
            sgb_v=17.02, slv=16.48, sli=15.55)
        yf = pd.read_csv(f"{F}/47Tuc_data/fiducial_lines.csv")
    d, ok, t, slv, sli, a, z = derive(raw, f"{ACS}/{ngcdir}/final/REAL/{ngc}R.XYVIQ", f"{ACS}/{ngcdir}/final/ARTS", ngc)
    print(f"{name}: derived {json.dumps(t)}\n  short/long V {slv}, I {sli}; AST zp {z}\n  reference {ref}")
    fid, n = fiducial(d.VIvega.values[ok], d.Vvega.values[ok], t["msto_vi"], t["sgb_v"])
    # traced fiducial vs Ying's: colour difference at fixed V, within SGB +/- 3 (V monotonic part: MS and RGB)
    for lo, hi, lab in ((t["sgb_v"] + 0.4, t["sgb_v"] + 3.0, "MS"), (t["sgb_v"] - 3.0, t["sgb_v"] - 0.6, "RGB")):
        mm = (fid.v > lo) & (fid.v < hi)
        yo = yf.sort_values("v")
        if lab == "MS":
            yo = yo[yo.v > t["msto_v"]]; f = fid[mm & (fid.v > t["msto_v"])]
        else:
            yo = yo[yo.v < t["sgb_v"] - 0.3]; f = fid[mm]
        dc = f.vi.values - np.interp(f.v.values, yo.v.values, yo.vi.values)
        print(f"  traced - Ying fiducial colour, {lab} ({lo:.2f}-{hi:.2f}): median {np.median(dc):+.4f}, max |d| {np.abs(dc).max():.4f}")
    plot(f"{H}/check_{name}.png", d, ok, t, fid, f"{name} rule check", slv, sli, yf)


def main():
    if sys.argv[1].startswith("--check"):
        return check(sys.argv[1].split("-")[-1])
    cl, ngcdir, ngc = sys.argv[1:4]
    src = f"{ACS}/{ngcdir}/final"
    out = f"{H}/{cl}"
    os.makedirs(out, exist_ok=True)
    raw = f"{src}/REAL/{ngc}R.RDVIQ.cal.adj.zpt"
    shutil.copyfile(raw, f"{out}/{cl}.dat")
    d, ok, t, slv, sli, a, z = derive(f"{out}/{cl}.dat", f"{src}/REAL/{ngc}R.XYVIQ", f"{src}/ARTS", ngc)
    a.to_csv(f"{out}/{cl}artstars.csv", index=False, float_format="%.4f")
    fid, n = fiducial(d.VIvega.values[ok], d.Vvega.values[ok], t["msto_vi"], t["sgb_v"])
    fid.to_csv(f"{out}/fiducial_lines.csv", index=False)
    info = dict(cluster=cl, ngc=ngc, raw=raw, n_raw=int(len(d)), n_ast=int(len(a)), **t, short_long_v=slv[0],
                long_share_v=slv[1], short_long_i=sli[0], long_share_i=sli[1], zp_v=round(z[0], 4),
                zp_i=round(z[1], 4), zp_n_ast=z[2], fiducial_points=int(len(fid)), fiducial_trace_stars=n)
    json.dump(info, open(f"{out}/prep.json", "w"), indent=1)
    print(json.dumps(info, indent=1))
    plot(f"{out}/prep.png", d, ok, t, fid, f"{cl} ({ngc})", slv, sli)


if __name__ == "__main__":
    main()
