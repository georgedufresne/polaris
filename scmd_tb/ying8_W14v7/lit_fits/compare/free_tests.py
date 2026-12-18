#!/usr/bin/env python3
"""Tests from existing M30 results (no new sCMDs), W in Ying's colours (M30_WVC_refined) vs Ying's isochrones
(M30_yingiso_refined), the 972 shared sets:
  T2 paired age profile: per age, the best z over sets and the number of sets passing (z <= 3), inside Ying's box
     (mu 14.6-14.9, E 0-0.10), with the median best-cell mu0 and E; Ying's turnoff mass per age (his isochrones; median
     over sets) against his track masses 0.68 / 0.70 / 0.75 (above ~0.70 the turnoff is interpolated across the 0.05 gap).
  T3 in-support W: the strict posterior on sets inside W's training support only (FGRY, FGRZ >= 0.6; KTTAU 1 was dropped
     before any W fit), and the per-set W - Ying best-age difference split by boundary condition (KTTAU 0 / 5).
  T4 audit of Ying's isochrones at 12 / 14 / 15 / 16 Gyr: points in the fit window, mass monotonicity and smallest mass
     step after the turnoff, points between the turnoff and the subgiant knee.
  T6 distance prior: posterior_lit's "prior" rule with Baumgardt & Vasiliev 2021 (8.46 +- 0.09 kpc: mu0 14.637 +- 0.023;
     also sd 0.05) and the literature E68 0.0477 +- 0.0112, on each fit's whole literature grid.
    free_tests.py -> free_tests.txt, free_tests.png (this folder)"""
import os, sys
import h5py
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
E8 = os.path.dirname(L)
sys.path.insert(0, L)
import posterior_lit as PL  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
VAR = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/m30_1000/var/varfeh-231.{run}"
FITS = {"W, Ying's colours": ("M30_WVC_refined", "#257de0"), "Ying's isochrones": ("M30_yingiso_refined", "#f47230")}
R = PL.R
out = []


def load(fit, shared):
    G = f"{L}/fits/{fit}"
    lim = {int(k): v for k, v in pd.read_json(f"{G}/age_limits.json", typ="series").items()}
    raw = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
    rows = raw[(raw.age_gyr < raw.simulation_id.map(lim) - 1e-6) & raw.simulation_id.isin(shared)]
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values
    return rows, boot


shared = sorted(set(int(x) for x in open(f"{L}/fits/M30_WVC_refined/runs.txt").read().split())
                & set(int(x) for x in open(f"{L}/fits/M30_yingiso_refined/runs.txt").read().split()))
mc = PL.P.read_mc_inputs(VAR, shared).set_index("simulation_id")
data = {lab: load(fit, shared) for lab, (fit, _) in FITS.items()}

# ---------------------------------------------------------------- T2 paired age profile
inbox = lambda r: r[r.distance_modulus.between(14.6 - 1e-6, 14.9 + 1e-6) & r.extinction_ebv.between(-1e-6, 0.1 + 1e-6)]
prof = {}
out.append("T2 paired age profile, Ying's box: age | best z | sets passing (z<=3) | median mu0, E of the passing best cells")
for lab, (rows, boot) in data.items():
    m0, s0 = boot.mean(), boot.std()
    b = inbox(rows).sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr"])
    b = b.assign(z=(b.ks_statistic - m0) / s0, mu0=b.distance_modulus - R * b.extinction_ebv)
    g = b.groupby("age_gyr")
    p = pd.DataFrame(dict(zbest=g.z.min(), z10=g.z.quantile(0.10), npass=g.z.apply(lambda z: int((z <= 3).sum())),
                          mu0=g.apply(lambda x: x[x.z <= 3].mu0.median()), E=g.apply(lambda x: x[x.z <= 3].extinction_ebv.median())))
    prof[lab] = p
    out.append(f"  {lab}:")
    for a, r in p.iterrows():
        if abs(a * 2 - round(a * 2)) < 1e-6:
            out.append(f"    {a:5.1f} | {r.zbest:+5.2f} | {int(r.npass):4d} | {r.mu0:.3f} {r.E:.4f}")
# Ying's turnoff mass per age (his isochrones; median over 60 shared sets)
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
sys.path.insert(0, f"{L}/hypo/code")
from feat import y_block  # noqa: E402
tom, audit = {}, []
for age in np.round(np.arange(10.0, 16.01, 0.2), 1):
    ms = []
    for r in shared[::16]:
        try:
            m, v, c = y_block(h5, r, age)
        except Exception:                                            # noqa: BLE001
            continue
        o = np.argsort(m); m, v, c = m[o], v[o], c[o]
        i = int(np.argmin(np.where(m < 1.2, c, 9)))
        ms.append(m[i])
        if age in (12.0, 14.0, 15.0, 16.0):
            tip = int(np.argmin(v)); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
            dm = np.diff(m[i:tip + 1])
            win = ((v + 14.75 >= 16.0) & (v + 14.75 <= 20.0)).sum()
            audit.append((age, win, int((np.diff(m[:tip + 1]) <= 0).sum()), float(dm.min()) if len(dm) else np.nan, j - i, tip - i))
    tom[age] = np.median(ms)
out.append("  Ying's turnoff mass (median): " + " ".join(f"{a:.1f}:{m:.3f}" for a, m in tom.items() if abs(a - round(a)) < 1e-6 or a in (14.6, 15.6)))
cross = [a for a, m in tom.items() if m < 0.75]
out.append(f"  his turnoff falls below his 0.75 Msun track at {min(cross) if cross else 'n/a'} Gyr (tracks 0.68, 0.70, 0.75 Msun)")

# ---------------------------------------------------------------- T4 audit of his isochrones
a = pd.DataFrame(audit, columns=["age", "pts_in_window", "mass_nonincreasing", "min_mass_step_postTO", "pts_TO_to_knee", "pts_TO_to_tip"])
out.append("\nT4 Ying's isochrones (median over 60 sets): points in the fit window (mu 14.75), non-increasing mass steps, smallest"
           " mass step after the turnoff, points turnoff->knee, turnoff->tip")
for age, x in a.groupby("age"):
    out.append(f"  {age:4.1f} Gyr: window {x.pts_in_window.median():.0f}, non-increasing {x.mass_nonincreasing.median():.0f} "
               f"(max {x.mass_nonincreasing.max()}), min step {x.min_mass_step_postTO.median():.2e}, TO->knee "
               f"{x.pts_TO_to_knee.median():.0f}, TO->tip {x.pts_TO_to_tip.median():.0f}")

# ---------------------------------------------------------------- T3 in-support W
out.append("\nT3 in-support sets (FGRY, FGRZ >= 0.6): strict posterior in Ying's box")
ins = set(mc.index[(mc.FGRY >= 0.6) & (mc.FGRZ >= 0.6)])
for lab, (rows, boot) in data.items():
    m0, s0 = boot.mean(), boot.std(); K = PL.Kernel(boot)
    for name, sel in (("all shared", None), ("in support", ins)):
        r = inbox(rows) if sel is None else inbox(rows[rows.simulation_id.isin(sel)])
        w = PL.variant(r, K, m0, s0, None, mode="flat"); p = w.P_KS_normalized
        out.append(f"  {lab:18s} {name:11s} ({r.simulation_id.nunique()} sets): age {np.sum(p * w.age_gyr):.2f}, "
                   f"weight < 14 Gyr {p[w.age_gyr < 14].sum():.3f}")
bb = {}
for lab, (rows, boot) in data.items():
    m0, s0 = boot.mean(), boot.std()
    b = inbox(rows).sort_values("ks_statistic").drop_duplicates("simulation_id").set_index("simulation_id")
    bb[lab] = b.assign(z=(b.ks_statistic - m0) / s0)
pr = bb["W, Ying's colours"].join(bb["Ying's isochrones"], lsuffix="_w", rsuffix="_y", how="inner").join(mc[["KTTAU", "FGRY", "FGRZ"]])
pr["d"] = pr.age_gyr_w - pr.age_gyr_y
for k, x in pr.groupby("KTTAU"):
    both = x[(x.z_w <= 3) & (x.z_y <= 3)]
    out.append(f"  KTTAU {k:.0f}: {len(x)} sets, per-set best age W - Ying median {x.d.median():+.2f} (both passing: {len(both)} sets, "
               f"{both.d.median():+.2f}); W best >= 14 Gyr in {(x[x.z_w <= 3].age_gyr_w >= 14).mean():.2f} of W-passing sets")

# ---------------------------------------------------------------- T6 distance prior
out.append("\nT6 Gaussian priors (posterior_lit 'prior' rule, whole literature grid): mu0 from Baumgardt & Vasiliev 2021, E68 literature")
for sd in (0.023, 0.05):
    prior = dict(mu0=14.637, mu0_sd=sd, E68=0.0477, E68_sd=0.0112)
    for lab, (rows, boot) in data.items():
        m0, s0 = boot.mean(), boot.std(); K = PL.Kernel(boot)
        w = PL.variant(rows, K, m0, s0, prior, mode="prior"); p = w.P_KS_normalized
        mu0 = np.sum(p * (w.distance_modulus - R * w.extinction_ebv)); e = np.sum(p * w.extinction_ebv)
        a_ = np.sum(p * w.age_gyr); sd_a = np.sqrt(np.sum(p * (w.age_gyr - a_) ** 2))
        out.append(f"  sd(mu0) {sd:.3f} {lab:18s}: age {a_:.2f} +- {sd_a:.2f}, mu0 {mu0:.3f}, E {e:.4f}, weight < 14 Gyr "
                   f"{p[w.age_gyr < 14].sum():.2f}")
    prior0 = dict(mu0=14.637, mu0_sd=sd, E68=0.05, E68_sd=10.0)          # distance only (E effectively free)
    for lab, (rows, boot) in data.items():
        m0, s0 = boot.mean(), boot.std(); K = PL.Kernel(boot)
        w = PL.variant(rows, K, m0, s0, prior0, mode="prior"); p = w.P_KS_normalized
        out.append(f"  sd(mu0) {sd:.3f} {lab:18s} distance prior only: age {np.sum(p * w.age_gyr):.2f}, "
                   f"E {np.sum(p * w.extinction_ebv):.4f}")

txt = "\n".join(out)
open(f"{HERE}/free_tests.txt", "w").write(txt + "\n")
print(txt)

# ---------------------------------------------------------------- figure: T2
INK, MUTED = "#1a1a1a", "#5f5e5a"
fig, axs = plt.subplots(1, 4, figsize=(18, 4.6))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
for lab, (fit, col) in FITS.items():
    p = prof[lab]
    axs[0].plot(p.index, p.zbest, color=col, lw=2, label=lab)
    axs[1].plot(p.index, p.npass, color=col, lw=2)
    axs[2].plot(p.index, p.mu0, color=col, lw=2)
axs[0].axhline(3, color=MUTED, lw=0.8, ls="--"); axs[0].set_ylabel("best z in Ying's box", color=INK); axs[0].set_ylim(0, 8)
axs[1].set_ylabel("sets passing (z ≤ 3)", color=INK)
axs[2].axhspan(14.637 - 0.023, 14.637 + 0.023, color="#d9d8d4", lw=0); axs[2].set_ylabel("median μ0 of passing best cells", color=INK)
axs[3].plot(list(tom), list(tom.values()), color="#f47230", lw=2)
for m in (0.68, 0.70, 0.75):
    axs[3].axhline(m, color=MUTED, lw=0.8, ls=":"); axs[3].text(10.05, m + 0.002, f"his {m:.2f} Msun track", fontsize=8, color=MUTED)
axs[3].set_ylabel("Ying's turnoff mass (Msun)", color=INK)
for ax in axs:
    ax.set_xlabel("Age (Gyr)", color=INK)
axs[0].legend(frameon=False, fontsize=9)
axs[2].set_title("band: Baumgardt & Vasiliev 2021", fontsize=9, color=MUTED, loc="left")
fig.suptitle("M30, 972 shared sets, Ying's box: per-age fit quality, passing sets, distance along the valley, and Ying's turnoff mass",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.99, top=0.86, bottom=0.13, wspace=0.28)
fig.savefig(f"{HERE}/free_tests.png", dpi=130, facecolor="white")
