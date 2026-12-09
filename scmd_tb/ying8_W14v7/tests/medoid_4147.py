#!/usr/bin/env python3
"""NGC 4147: Martin Ying's isochrones vs ours (W v1.4) for the same 983 Monte Carlo sets, at fixed ages: the medoid
isochrone, the +-1 sigma isochrones from the medoid, and the 1 and 2 sigma perpendicular bands, following the user's
~/1_sig_2sig_isochone_plot_medoid_HST.py (create_mc_isochrone_ensemble_plot, perp_bands_simple copied unchanged), with
two changes forced by his files, which give only mass, F606W and F606W-F814W (no log L, no Teff):
  - the medoid search interpolates colour on a common M_F814W grid (mass-ordered ridge cut at its brightest point)
    instead of log L, for both sets;
  - the +-1 sigma isochrones are scored on the lower main sequence, 4.0 < M_F814W < 6.5 (the script's "lower MS"
    comment; its literal M_814 < 4 would be the turnoff and giant branch at this metallicity).
W magnitudes: MIST ACS/WFC BCs at [Fe/H] -1.75 (inputs/bc), as the fit. Observed stars: Ying's fit stars
(inputs/NGC4147/ying_NGC4147_fitstars_2dKS_ZPCR.dat) made absolute with his published mu 16.48 (F606W) and
E(V-I) 0.01, and with our W best fit (16.41, 0.002).
    medoid_4147.py   -> tests/medoid_4147.png, tests/medoid_4147.txt"""
import os
import sys

import h5py
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d

E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable   # noqa: E402

RUNS = [int(x) for x in open(f"{E}/fits/NGC4147_yingiso/runs.txt").read().split()]
AGES = (12.4, 14.0)
WISO = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_ngc4147w1000/{run}/isos/isochrones_example.txt"
BC = BCTable(f"{E}/inputs/bc/bc_mist_acs_wfc_fehm175.npz")
H5 = h5py.File(f"{E}/zenodo/NGC4147/NGC4147_MC_iso.h5", "r")
OUT = open(f"{E}/tests/medoid_4147.txt", "w")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.write(s + "\n")


def w_block(run, age):
    """One age of a W file by binary search on its fixed-width rows (24 fields of 28 characters, 695 + newline)."""
    path = WISO.format(run=run)
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"):
                break
            hdr += len(line)
        rl = len(line)
        n = (os.path.getsize(path) - hdr) // rl
        t = age * 1e9

        def age_at(i):
            fh.seek(hdr + i * rl)
            return float(fh.read(rl)[29:57])

        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)):
                    hi = mid
                else:
                    lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines(), usecols=(2, 7, 10, 12))
    rows = pd.DataFrame({"initial_mass": d[:, 0], "log_L": d[:, 1], "log_Teff": d[:, 2], "log_g": d[:, 3]})
    m = BC.absolute(rows)
    return d[:, 0], m["F606W"] - m["F814W"], m["F814W"]


def y_block(run, age):
    g = H5[f"{run}/isochrones/cmd/{int(round(age * 1000))}"]
    cols = [x.decode() for x in g["block0_items"][()]]
    v = g["block0_values"][()]
    mass, f606, col = v[:, cols.index("Mass")], v[:, cols.index("F606W")], v[:, cols.index("F814W")]  # his "F814W" = colour
    return mass, col, f606 - col


def perp_bands_simple(cx, cy, all_x, all_y, smooth_sigma=2, min_curves=10, stride=1, exclude_idx=None,
                      max_dy_frac=0.02):
    """Copied unchanged from ~/1_sig_2sig_isochone_plot_medoid_HST.py (prints removed)."""
    cx = np.asarray(cx, float); cy = np.asarray(cy, float); N = len(cx)
    dx = np.gradient(cx); dy = np.gradient(cy); nn = np.sqrt(dx * dx + dy * dy) + 1e-12
    tx = dx / nn; ty = dy / nn; nx = -ty; ny = tx
    for i in range(1, N):
        if nx[i] * nx[i - 1] + ny[i] * ny[i - 1] < 0:
            nx[i] = -nx[i]; ny[i] = -ny[i]
    stride = max(1, int(stride))
    sample_idx = np.arange(0, N, stride)
    if sample_idx[-1] != N - 1:
        sample_idx = np.append(sample_idx, N - 1)
    Ns = len(sample_idx)
    nx_s = nx[sample_idx]; ny_s = ny[sample_idx]
    K = len(all_x)
    use_k = [k for k in range(K) if k != exclude_idx]
    _ds = np.sqrt(np.diff(cx) ** 2 + np.diff(cy) ** 2)
    total_arc = np.sum(_ds) if len(_ds) > 0 else 1e-6
    max_tang = max_dy_frac * total_arc
    off = np.full((len(use_k), Ns), np.nan)
    for ki, k in enumerate(use_k):
        xk = np.asarray(all_x[k], float); yk = np.asarray(all_y[k], float)
        if len(xk) < 5:
            continue
        j_prev = None; win = 60
        for si in range(Ns):
            ci = sample_idx[si]
            if not (np.isfinite(cx[ci]) and np.isfinite(cy[ci])):
                continue
            tang_d = np.abs((xk - cx[ci]) * tx[ci] + (yk - cy[ci]) * ty[ci])
            if j_prev is None:
                j = int(np.argmin(tang_d))
            else:
                lo_w = max(0, j_prev - win); hi_w = min(len(yk), j_prev + win + 1)
                j = lo_w + int(np.argmin(tang_d[lo_w:hi_w]))
            if tang_d[j] > max_tang:
                j2 = int(np.argmin(tang_d))
                if tang_d[j2] > max_tang:
                    continue
                j = j2
            if not (np.isfinite(xk[j]) and np.isfinite(yk[j])):
                continue
            j_prev = j
            off[ki, si] = (xk[j] - cx[ci]) * nx_s[si] + (yk[j] - cy[ci]) * ny_s[si]
    ok_s = np.sum(np.isfinite(off), axis=0) >= min_curves
    with np.errstate(invalid="ignore"):
        p = {q: np.nanpercentile(off, q, axis=0) for q in (15.87, 84.13, 2.28, 97.72)}
    for q in p:
        p[q][~ok_s] = np.nan
    full = {}
    for q in p:
        g = np.isfinite(p[q])
        full[q] = np.interp(np.arange(N), sample_idx[g], p[q][g]) if g.sum() >= 2 else np.full(N, np.nan)
        if g.sum() >= 2:
            full[q][:sample_idx[g][0]] = np.nan; full[q][sample_idx[g][-1] + 1:] = np.nan
        if smooth_sigma:
            gg = np.isfinite(full[q])
            if gg.sum() > 5:
                full[q][gg] = gaussian_filter1d(full[q][gg], smooth_sigma)
    return {"1lo": (cx + full[15.87] * nx, cy + full[15.87] * ny), "1hi": (cx + full[84.13] * nx, cy + full[84.13] * ny),
            "2lo": (cx + full[2.28] * nx, cy + full[2.28] * ny), "2hi": (cx + full[97.72] * nx, cy + full[97.72] * ny)}


def ensemble(loader, age, label):
    isos = []
    for r in RUNS:
        try:
            mass, c, m = loader(r, age)
        except Exception:
            continue
        o = np.argsort(mass)
        mass, c, m = mass[o], np.asarray(c)[o], np.asarray(m)[o]
        ok = np.isfinite(c) & np.isfinite(m)
        if ok.sum() >= 10:
            isos.append(dict(run=r, mass=mass[ok], c=c[ok], m=m[ok]))
    # ridges: mass-ordered, cut at the brightest point (the tip), keep the monotonic part in M_F814W
    ridges = []
    for iso in isos:
        tip = int(np.argmin(iso["m"]))
        c, m = iso["c"][:tip + 1], iso["m"][:tip + 1]
        keep = m <= np.minimum.accumulate(m)          # drop points where M814 is not still getting brighter
        ridges.append((c[keep], m[keep]))
    lo = np.percentile([m.min() for _, m in ridges], 95)   # brightest common magnitude
    hi = np.percentile([m.max() for _, m in ridges], 5)
    grid = np.linspace(lo, hi, 200)
    C = np.array([interp1d(m[::-1], c[::-1], bounds_error=False, fill_value=np.nan)(grid) for c, m in ridges])
    V = np.isfinite(C).astype(float); Cf = np.where(np.isfinite(C), C, 0.0)
    nov = V @ V.T
    ss = np.maximum((Cf ** 2) @ V.T + V @ (Cf ** 2).T - 2 * Cf @ Cf.T, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        rms = np.sqrt(ss / np.maximum(nov, 1))
    rms[nov < 20] = np.inf
    np.fill_diagonal(rms, np.inf)
    fin = np.isfinite(rms)
    avg = np.where(fin.sum(1) > 0, np.where(fin, rms, 0).sum(1) / np.maximum(fin.sum(1), 1), np.inf)
    k = int(np.argmin(avg))
    med = isos[k]
    # +-1 sigma isochrones: mean signed colour offset from the medoid on the lower MS (4.0 < M814 < 6.5)
    mg = np.linspace(4.0, 6.5, 100)

    def ms_col(iso):
        s = (iso["m"] > 3.9) & (iso["m"] < 6.6)
        if s.sum() < 5:
            return np.full(len(mg), np.nan)
        o = np.argsort(iso["m"][s])
        return interp1d(iso["m"][s][o], iso["c"][s][o], bounds_error=False, fill_value=np.nan)(mg)
    mc = ms_col(med)
    off = np.array([np.nanmean(ms_col(iso) - mc) for iso in isos])
    off[k] = 0.0
    bnd = np.nanpercentile(np.abs(off), 68.27)
    pos, neg = np.where(off > 0)[0], np.where(off < 0)[0]
    kp, kn = pos[np.argmin(np.abs(off[pos] - bnd))], neg[np.argmin(np.abs(off[neg] + bnd))]
    bands = perp_bands_simple(med["c"], med["m"], [r[0] for r in ridges], [r[1] for r in ridges], stride=8, exclude_idx=k)
    # turnoff (bluest point) and subgiant point (0.05 redder, brighter side) of the medoid
    i = int(np.argmin(np.where(med["mass"] < 1.2, med["c"], 9)))
    j = i + int(np.argmax(med["c"][i:] >= med["c"][i] + 0.05))
    log(f"{label} {age} Gyr: {len(isos)} isochrones; medoid run {med['run']}; +1 sigma run {isos[kp]['run']} "
        f"({off[kp]:+.4f}), -1 sigma run {isos[kn]['run']} ({off[kn]:+.4f}); 1 sigma lower-MS colour boundary {bnd:.4f}; "
        f"medoid turnoff M814 {med['m'][i]:.3f} colour {med['c'][i]:.3f}, subgiant point M814 {med['m'][j]:.3f}")
    return dict(isos=isos, med=med, plus=isos[kp], minus=isos[kn], bands=bands, to=(med["c"][i], med["m"][i]),
                sgb=med["m"][j])


import matplotlib                                   # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402

obs = pd.read_csv(f"{E}/inputs/NGC4147/ying_NGC4147_fitstars_2dKS_ZPCR.dat")
SETS = (("W v1.4 (ours)", w_block, "#2a6fdb", "#9dbdf0"), ("Martin Ying's isochrones", y_block, "#d9622b", "#f2b896"))
fig, axes = plt.subplots(len(AGES), 3, figsize=(20, 8.6 * len(AGES)))
for row, age in enumerate(AGES):
    res = {lab: ensemble(fn, age, lab) for lab, fn, _, _ in SETS}
    for col, (xl, yl, data) in enumerate((((0.2, 1.1), (8.5, -1.0), None), ((0.35, 0.75), (5.2, 1.6), (16.48, 0.01)),
                                          ((0.35, 0.75), (5.2, 1.6), (16.41, 0.002)))):
        ax = axes[row, col]
        if data:
            mu, ev = data
            m606 = obs.v - mu
            ax.scatter(obs.vi - ev, m606 - (obs.vi - ev), s=0.6, c="0.55", alpha=0.5, linewidths=0, rasterized=True,
                       label=f"NGC 4147 fit stars (Ying's), mu {mu}, E {ev}")
        for lab, _, dark, light in SETS:
            r = res[lab]
            b = r["bands"]
            for lo_k, hi_k, a in (("2lo", "2hi", 0.18), ("1lo", "1hi", 0.30)):
                x = np.concatenate([b[lo_k][0], b[hi_k][0][::-1]]); y = np.concatenate([b[lo_k][1], b[hi_k][1][::-1]])
                ok = np.isfinite(x) & np.isfinite(y)
                ax.fill(x[ok], y[ok], color=light, alpha=a, lw=0)
            for k in ("plus", "minus"):
                ax.plot(r[k]["c"], r[k]["m"], color=dark, lw=1.0, ls="--")
            ax.plot(r["med"]["c"], r["med"]["m"], color=dark, lw=2.4,
                    label=f"{lab}: medoid (run {r['med']['run']}), dashed +-1 sigma, shading 1 and 2 sigma")
        ax.set_xlim(*xl); ax.set_ylim(*yl)
        ax.set_xlabel("F606W - F814W"); ax.set_ylabel("M F814W")
        ax.set_title(f"{age} Gyr" + ("" if col == 0 else f": turnoff, data at mu {data[0]}, E {data[1]}"), fontsize=12)
        if col == 0:
            ax.legend(fontsize=8.5, loc="upper right")
        elif row == 0:
            ax.legend(fontsize=8, loc="lower left", markerscale=8)
    w, y = res["W v1.4 (ours)"], res["Martin Ying's isochrones"]
    log(f"  {age} Gyr medoid difference W - Ying: turnoff M814 {w['to'][1] - y['to'][1]:+.3f}, turnoff colour "
        f"{w['to'][0] - y['to'][0]:+.3f}, subgiant point M814 {w['sgb'] - y['sgb']:+.3f}")
fig.suptitle("NGC 4147, same 983 Monte Carlo sets: W v1.4 vs Martin Ying's isochrones (medoid, +-1 sigma isochrones, "
             "1/2 sigma bands)", fontsize=14)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(f"{E}/tests/medoid_4147.png", dpi=110)
log(f"{E}/tests/medoid_4147.png")
