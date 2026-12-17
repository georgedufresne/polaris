#!/usr/bin/env python3
"""M30: the same physics set drawn three ways in the observed CMD, Ying's colour transformation for all (V&C + Sirianni at
the set's own [Fe/H], [a/Fe]; hypo t9 tables), each model placed at ITS OWN best cell of that set in Ying's box
(mu 14.6-14.9, E 0-0.10; combined_2d_ks_results of M30_WVC_refined and M30_yingiso_refined):
  Ying's isochrone at his best (age, mu, E); W at the SAME age and Ying's (mu, E); W at its own best (age, mu, E).
Residuals vs Ying (apparent CMD, fit window V 16-20, colour 0.246-1.246): colour at fixed V on the main sequence and on
the giant branch, V at fixed colour on the subgiant branch. W is rounded to 0.001 mag like Ying's files.
Sets: runs.txt of this folder (17). Also writes the per-set best cells used.
    same_isochrones.py -> same_isochrones.png, same_isochrones.txt"""
import os
import sys

import h5py
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from feat import BCTable, mags, w_block, y_block  # noqa: E402
from hypo_rescore import read_var  # noqa: E402

Z = os.path.dirname(os.path.abspath(__file__))
F = f"{E8}/lit_fits/fits"
BOX = ((14.6, 14.9), (0.0, 0.10))
WISO = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/{run}/isos/isochrones_example.txt"
INK, MUTED = "#1a1a1a", "#5f5e5a"
CY, CW, CW2 = "#f47230", "#257de0", "#9fc5f0"


def best_cells(fit, runs):
    d = pd.read_csv(f"{F}/{fit}/combined_2d_ks_results.csv",
                    usecols=["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"])
    d = d[d.simulation_id.isin(runs) & d.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6)
          & d.extinction_ebv.between(BOX[1][0] - 1e-6, BOX[1][1] + 1e-6)]
    boot = pd.read_csv(f"{F}/{fit}/bootstrap_2d_ks_results.csv").ks_statistic
    b = d.sort_values("ks_statistic").drop_duplicates("simulation_id").set_index("simulation_id")
    return b.assign(z=(b.ks_statistic - boot.mean()) / boot.std())


def branches(mass, v, c):
    o = np.argsort(mass)
    mass, v, c = mass[o], v[o], c[o]
    tip = int(np.argmin(v))
    mass, v, c = mass[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(mass < 1.2, c, 9)))
    return (v[:i + 1], c[:i + 1]), (v[i:], c[i:]), c[i], v[i]


def resid(model, ying):
    """colour at fixed V (MS: V > V_TO(Ying) + 0.3; RGB: V < V_SGB - 0.5) and V at fixed colour on the SGB."""
    (vm, cm), (vg, cg), _, _ = model
    (vy, cy), (vgy, cgy), cto, vto = ying
    j = int(np.argmax(cgy >= cto + 0.05))
    vsgb = vgy[j]
    gms = np.linspace(vto + 0.3, 20.0, 60)
    grg = np.linspace(16.0, vsgb - 0.5, 40)
    ms = np.interp(gms, vm[::-1], cm[::-1]) - np.interp(gms, vy[::-1], cy[::-1])
    o, oy = np.argsort(vg), np.argsort(vgy)
    rg = np.interp(grg, vg[o], cg[o]) - np.interp(grg, vgy[oy], cgy[oy])
    gsg = np.linspace(cto + 0.02, cto + 0.12, 30)

    def v_at(v, c):                         # SGB: first crossing of each colour after the turnoff
        k = np.maximum.accumulate(c)
        u, idx = np.unique(k, return_index=True)
        return np.interp(gsg, u, v[idx])
    sg = v_at(vg, cg) - v_at(vgy, cgy)
    return (gms - vto, ms), (grg - vsgb, rg), (gsg - cto, sg)


runs = [int(x) for x in open(f"{Z}/runs.txt").read().split()]
bw, by = best_cells("M30_WVC_refined", runs), best_cells("M30_yingiso_refined", runs)
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
R = {"same age, Ying's (μ, E)": [], "W's own best cell": []}
PER = []
lines, show = ["run  Ying best (age, mu, E, z)  |  W best (age, mu, E, z)"], None
for r in runs:
    if r not in bw.index or r not in by.index:
        continue
    v = read_var(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{r}")
    bc = BCTable(f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz")
    y, w = by.loc[r], bw.loc[r]
    lines.append(f"{r}  {y.age_gyr:5.1f} {y.distance_modulus:6.2f} {y.extinction_ebv:6.3f} {y.z:+5.2f}  |  "
                 f"{w.age_gyr:5.1f} {w.distance_modulus:6.2f} {w.extinction_ebv:6.3f} {w.z:+5.2f}")
    m, v6, c = y_block(h5, r, round(y.age_gyr * 5) / 5)
    Y = branches(m, v6 + y.distance_modulus, c + y.extinction_ebv)
    cur = {}
    for lab, (age, mu, e) in (("same age, Ying's (μ, E)", (y.age_gyr, y.distance_modulus, y.extinction_ebv)),
                              ("W's own best cell", (w.age_gyr, w.distance_modulus, w.extinction_ebv))):
        mm, v6w, cw = mags(w_block(WISO.format(run=r), round(age, 1)), bc)
        Wb = branches(mm, np.round(v6w, 3) + mu, np.round(cw, 3) + e)
        R[lab].append(resid(Wb, Y))
        cur[lab] = Wb
        if lab.startswith("same"):
            q = R[lab][-1]
            PER.append(dict(run=r, mlt=v["CMIXLA"], feh=v["FeH"], afe=v["alphafe"], cocoef=v["cocoef"], y_z=y.z, w_z=w.z,
                            w_age=w.age_gyr, ms=float(np.nanmean(q[0][1])), rgb=float(np.nanmean(q[1][1])),
                            sgb=float(np.nanmean(q[2][1]))))
    if show is None and y.z <= 3 and w.z <= 3:
        show = (r, y, w, Y, cur)
txt = "\n".join(lines)
summ = []
for lab, rs in R.items():
    ms = np.array([x[0][1] for x in rs]); rg = np.array([x[1][1] for x in rs]); sg = np.array([x[2][1] for x in rs])
    summ.append(f"{lab}: W - Ying median over {len(rs)} sets: MS colour (TO+0.3..V 20) {np.nanmedian(ms):+.4f}, "
                f"upper MS (TO+0.3..+1) {np.nanmedian(ms[:, :12]):+.4f}, lower (V 19-20) {np.nanmedian(ms[:, -12:]):+.4f}; "
                f"RGB colour {np.nanmedian(rg):+.4f}; SGB V at fixed colour {np.nanmedian(sg):+.4f}")
txt += "\n\n" + "\n".join(summ)
per = pd.DataFrame(PER)
per.to_csv(f"{Z}/same_isochrones_perset.csv", index=False)
txt += "\n\nper set, W - Ying at the same age and Ying's (mu, E): correlation with the set's inputs (17 sets)\n"
for c in ("ms", "rgb", "sgb"):
    txt += f"  {c}: " + ", ".join(f"r({k}) {np.corrcoef(per[c], per[k])[0, 1]:+.2f}" for k in ("mlt", "feh", "afe", "cocoef")) + "\n"
fit = np.polyfit(per.mlt, per.rgb, 1)
txt += f"  RGB colour residual = {fit[0]:+.4f} x (alpha_MLT - 1.7) {np.polyval(fit, 1.7):+.4f}"

open(f"{Z}/same_isochrones.txt", "w").write(txt + "\n")
print(txt)

fig, axs = plt.subplots(1, 4, figsize=(18, 5.6), gridspec_kw=dict(width_ratios=[1.25, 1, 1, 1]))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
r, y, w, Y, cur = show
ax = axs[0]
for (vv, cc), (vg, cg), *_ in [Y]:
    ax.plot(np.r_[cc, cg], np.r_[vv, vg], color=CY, lw=2.2, label=f"Ying {y.age_gyr:.1f} Gyr, μ {y.distance_modulus:.2f}, E {y.extinction_ebv:.3f}")
(vv, cc), (vg, cg), *_ = cur["same age, Ying's (μ, E)"]
ax.plot(np.r_[cc, cg], np.r_[vv, vg], color=CW2, lw=1.6, ls="--", label=f"W same age and (μ, E)")
(vv, cc), (vg, cg), *_ = cur["W's own best cell"]
ax.plot(np.r_[cc, cg], np.r_[vv, vg], color=CW, lw=2, label=f"W {w.age_gyr:.1f} Gyr, μ {w.distance_modulus:.2f}, E {w.extinction_ebv:.3f}")
ax.set_xlim(0.30, 0.95); ax.set_ylim(20.2, 15.8)
ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK)
ax.set_title(f"Set {r} at each model's best cell", fontsize=10, color=INK, loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower left")
for k, (ttl, xl, yl) in enumerate([("Main sequence: colour at fixed V", "V − V_TO(Ying)", "Δ colour (W − Ying)"),
                                   ("Giant branch: colour at fixed V", "V − V_SGB(Ying)", "Δ colour (W − Ying)"),
                                   ("Subgiant branch: V at fixed colour", "colour − TO colour (Ying)", "Δ F606W (W − Ying)")]):
    ax = axs[k + 1]
    for lab, col, ls in (("same age, Ying's (μ, E)", CW2, "--"), ("W's own best cell", CW, "-")):
        x = R[lab][0][k][0]
        a = np.array([q[k][1] for q in R[lab]])
        xs = np.array([q[k][0] for q in R[lab]])
        xm = np.nanmedian(xs, axis=0)
        ax.fill_between(xm, np.nanpercentile(a, 16, axis=0), np.nanpercentile(a, 84, axis=0), color=col, alpha=0.18, lw=0)
        ax.plot(xm, np.nanmedian(a, axis=0), color=col, lw=2, ls=ls, label=lab)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_title(ttl, fontsize=10, color=INK, loc="left"); ax.set_xlabel(xl, color=INK); ax.set_ylabel(yl, color=INK)
    if k == 2:
        ax.invert_yaxis()
axs[1].legend(frameon=False, fontsize=8, loc="best")
fig.suptitle(f"M30: W vs Ying's isochrones for the same physics set, both in Ying's colours "
             f"(median and 16–84 % over {len(R['W' + chr(39) + 's own best cell'])} sets; W rounded to 0.001 mag like his files)",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.99, top=0.86, bottom=0.12, wspace=0.28)
fig.savefig(f"{Z}/same_isochrones.png", dpi=130, facecolor="white")
