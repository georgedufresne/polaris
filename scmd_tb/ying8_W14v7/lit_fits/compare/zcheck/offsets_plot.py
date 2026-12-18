#!/usr/bin/env python3
"""W minus Ying for the same physics set and age, both in Ying's colour transformation (W through the V&C table at the
set's composition), absolute magnitudes, 17 M30 sets (runs.txt), 12 / 14 / 16 Gyr; median over sets (16-84 % band at
16 Gyr):
  (a) colour at fixed M606 on the main sequence and turnoff branch;  (b) colour at fixed M606 on the giant branch;
  (c) mass at fixed M606 on the main sequence;                      (d) M606 at fixed colour on the subgiant branch;
  (e) star share per 0.1 mag of M606 (IMF dN/dM ~ M^-0.80, isochrone only), W / Ying - 1;
  (f) cumulative star fraction from the faint end, W - Ying (a 1D view of what the KS compares).
    offsets_plot.py -> offsets_plot.png, offsets_plot.npz"""
import os, sys
import h5py, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block   # noqa: E402
from hypo_rescore import read_var                    # noqa: E402
Z = os.path.dirname(os.path.abspath(__file__))
AGES = (12.0, 14.0, 16.0)
COL = {12.0: "#9fc5f0", 14.0: "#4f94e0", 16.0: "#1a4f9c"}
INK, MUTED = "#1a1a1a", "#5f5e5a"
G_MS = np.linspace(4.3, 6.2, 60)          # M606 grid on the main sequence (below every turnoff)
G_RG = np.linspace(0.6, 2.8, 50)          # giant branch
G_SG = np.linspace(0.02, 0.12, 30)        # colour - turnoff colour on the subgiant branch
EDGES = np.arange(0.5, 6.51, 0.1)         # LF bins


def branches(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    tip = int(np.argmin(v)); m, v, c = m[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(m < 1.2, c, 9))); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    return m, v, c, i, j


def feats(m, v, c):
    m, v, c, i, j = branches(m, v, c)
    vm, cm, mm = v[:i + 1], c[:i + 1], m[:i + 1]; o = np.argsort(vm)
    ms_c, ms_m = np.interp(G_MS, vm[o], cm[o]), np.interp(G_MS, vm[o], mm[o])
    vg, cg = v[j:], c[j:]; o = np.argsort(vg)
    rg_c = np.interp(G_RG, vg[o], cg[o])
    k = np.maximum.accumulate(c[i:j + 1] - c[i]); u, idx = np.unique(k, return_index=True)
    sg_v = np.interp(G_SG, u, v[i:j + 1][idx])
    mmd = np.linspace(m[0], m[-1], 400000); vv = np.interp(mmd, m, v); w = mmd ** -0.8
    h, _ = np.histogram(vv, bins=EDGES, weights=w)
    return ms_c, rg_c, ms_m, sg_v, h / h.sum()


runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()]
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
R = {a: [] for a in AGES}
TRK = {a: [] for a in AGES}
for r in runs:
    vv = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
    bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(vv['FeH'],2):+.2f}_afe{round(vv['alphafe'],2):+.2f}.npz")
    for a in AGES:
        ym, yv, yc = y_block(h5, r, a)
        wm, wv, wc = mags(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{r}/isos/isochrones_example.txt", a), bc)
        fy, fw = feats(np.asarray(ym), np.asarray(yv), np.asarray(yc)), feats(np.asarray(wm), np.asarray(wv), np.asarray(wc))
        bm, bv, bc_, bi, bj = branches(np.asarray(ym), np.asarray(yv), np.asarray(yc))
        TRK[a].append([np.interp(M, bm[:bi + 1], bv[:bi + 1]) if M <= bm[bi] else np.nan for M in (0.68, 0.70, 0.75)])
        R[a].append((fw[0] - fy[0], fw[1] - fy[1], fw[2] - fy[2], fw[3] - fy[3], fw[4] / np.maximum(fy[4], 1e-12) - 1,
                     np.cumsum(fw[4][::-1])[::-1] - np.cumsum(fy[4][::-1])[::-1], fy[4]))
np.savez(f"{Z}/offsets_plot.npz", **{f"a{int(a)}_{k}": np.array([x[k] for x in R[a]]) for a in AGES for k in range(7)})

fig, axs = plt.subplots(2, 3, figsize=(17, 9))
spec = [(axs[0, 0], 0, G_MS, "M606 (main sequence)", "Δ colour  W − Ying", "(a) MS colour at fixed magnitude"),
        (axs[0, 1], 1, G_RG, "M606 (giant branch)", "Δ colour  W − Ying", "(b) RGB colour at fixed magnitude"),
        (axs[0, 2], 2, G_MS, "M606 (main sequence)", "Δ mass  W − Ying (Msun)", "(c) mass at fixed magnitude"),
        (axs[1, 0], 3, G_SG, "colour − turnoff colour (subgiant branch)", "Δ M606  W − Ying", "(d) SGB magnitude at fixed colour"),
        (axs[1, 1], 4, 0.5 * (EDGES[1:] + EDGES[:-1]), "M606", "W / Ying − 1", "(e) stars per 0.1 mag (luminosity function)"),
        (axs[1, 2], 5, 0.5 * (EDGES[1:] + EDGES[:-1]), "M606", "Δ fraction of stars fainter than M606", "(f) cumulative star fraction, W − Ying")]
for ax, k, x, xl, yl, ttl in spec:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    for a in AGES:
        y = np.array([q[k] for q in R[a]])
        if k == 4:                                   # only bins holding stars in both
            ok = np.median(np.array([q[6] for q in R[a]]), axis=0) > 1e-3
            y = np.where(ok, y, np.nan)
        med = np.nanmedian(y, axis=0)
        if a == 16.0:
            ax.fill_between(x, np.nanpercentile(y, 16, axis=0), np.nanpercentile(y, 84, axis=0), color=COL[a], alpha=0.18, lw=0)
        ax.plot(x, med, color=COL[a], lw=2, label=f"{a:.0f} Gyr")
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xlabel(xl, color=INK); ax.set_ylabel(yl, color=INK); ax.set_title(ttl, fontsize=10, color=INK, loc="left")
    if k == 3:
        ax.invert_yaxis()
    if k == 4:
        ax.set_ylim(-0.4, 0.4)
for a in AGES:
    t = np.nanmedian(np.array(TRK[a]), axis=0)
    print(f"{a:.0f} Gyr: Ying's 0.68 / 0.70 / 0.75 Msun tracks sit at M606 " + " / ".join(f"{x:.2f}" for x in t))
    for ax in (axs[0, 2], axs[1, 1], axs[1, 2], axs[0, 0]):
        for x, ls in zip(t, (":", "--", "-.")):
            if np.isfinite(x):
                ax.axvline(x, color=COL[a], lw=1, ls=ls, alpha=0.9)
axs[0, 2].text(0.02, 0.04, "vertical lines: Ying's track masses 0.68 (dotted), 0.70 (dashed), 0.75 (dash-dot) Msun, per age",
               transform=axs[0, 2].transAxes, fontsize=8, color=MUTED)
axs[0, 0].legend(frameon=False, fontsize=9)
fig.suptitle("M30: W minus Ying's isochrones, same physics set and age, both in Ying's colours (median of 17 sets; band 16–84 % at 16 Gyr)",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.05, right=0.99, top=0.91, bottom=0.07, hspace=0.32, wspace=0.27)
fig.savefig(f"{Z}/offsets_plot.png", dpi=125, facecolor="white")
print("saved")
