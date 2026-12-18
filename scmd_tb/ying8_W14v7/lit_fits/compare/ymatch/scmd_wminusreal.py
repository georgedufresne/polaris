#!/usr/bin/env python3
"""W minus the real tracks, synthetic CMD against synthetic CMD, with everything else identical: same physics set, same
age, same (mu, E) (the real tracks' best cell at that age in Ying's box), same production code, data, artificial stars,
cut and random numbers (CRN seeds). Ages 12, 13, 14 Gyr (the real-track isochrones are trustworthy to 14 Gyr).
  col 1  star density W - real (in data stars per pixel)
  col 2  share of stars per CMD region: data, real, W; and W - real in sigma of the data count
  col 3  cumulative F606W distribution: real - data, W - data, and W - real (what the KS sees in one dimension)
    scmd_wminusreal.py [RUN] -> scmd_wminusreal.png, scmd_wminusreal.txt"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
INK, MUTED, BLUE, GREY = "#1a1a1a", "#5f5e5a", "#257de0", "#b4b2a9"
run = int(sys.argv[1]) if len(sys.argv) > 1 else 20814
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
R = pd.concat([pd.read_csv(f, usecols=COLS) for f in glob.glob(f"{F}/M30_D4F/units/{run}/*.ks.csv")])
R = R[R.distance_modulus.between(14.6 - 1e-6, 14.9 + 1e-6) & R.extinction_ebv.between(-1e-6, 0.1 + 1e-6)]


def ctx_of(fit):
    js = json.load(open(f"{F}/{fit}/setup.json"))
    S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
    return S, context(S)


def big(S, ctx, age, mu, e, n=12):
    _, make = ctx.model(run, age)
    cats = [make(np.random.RandomState(S.crn_seed + k), float(mu), float(e)) for k in range(n)]
    p = ctx.points(np.vstack([c for c in cats if c is not None]))
    return p[_window(p, S.ks_window)]


Sw, Cw = ctx_of("M30_WYM"); Sr, Cr = ctx_of("M30_D4F")
obs = Cr.obs3; nobs = len(obs); sgb = Sr.sgb_v
REG = [("lower RGB", -9, sgb - 0.4), ("SGB", sgb - 0.4, sgb + 0.15), ("turnoff", sgb + 0.15, sgb + 0.95),
       ("upper MS", sgb + 0.95, sgb + 1.55), ("lower MS", sgb + 1.55, 99)]
share = lambda p: np.array([np.mean((p[:, 1] >= lo) & (p[:, 1] < hi)) for _, lo, hi in REG])
xb, yb = np.arange(0.40, 0.80, 0.006), np.arange(16.0, 20.0, 0.04)
vv = np.linspace(16.0, 20.0, 400)
cd = lambda p: np.searchsorted(np.sort(p[:, 1]), vv) / len(p)
AGES = (12.0, 13.0, 14.0)
fig, axs = plt.subplots(len(AGES), 3, figsize=(19, 5.4 * len(AGES)), gridspec_kw=dict(width_ratios=[1, 1.05, 1.15]))
out = [f"set {run}: W (Ying-matched, age head v7) - real fine-mass tracks, same age and cell (the real tracks' best in Ying's box)"]
for i, age in enumerate(AGES):
    b = R[(R.age_gyr - age).abs() < 1e-6].sort_values("ks_statistic").iloc[0]
    mu, e = b.distance_modulus, b.extinction_ebv
    pr, pw = big(Sr, Cr, age, mu, e), big(Sw, Cw, age, mu, e)
    for ax in axs[i]:
        ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    ax = axs[i, 0]
    hw, _, _ = np.histogram2d(pw[:, 0], pw[:, 1], bins=(xb, yb)); hr, _, _ = np.histogram2d(pr[:, 0], pr[:, 1], bins=(xb, yb))
    d = (hw / hw.sum() - hr / hr.sum()) * nobs
    lim = max(np.nanpercentile(np.abs(d[d != 0]), 99), 1)
    im = ax.pcolormesh(xb, yb, d.T, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="flat")
    ax.set_xlim(0.40, 0.80); ax.set_ylim(20.0, 16.6); ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK)
    fig.colorbar(im, ax=ax, label="W − real, data stars per pixel")
    ax.set_title(f"{age:.0f} Gyr, μ {mu:.2f}, E {e:.3f}: red = more stars in W, blue = more in real", fontsize=10, color=INK, loc="left")
    ax = axs[i, 1]
    sd, sr, sw = share(obs), share(pr), share(pw)
    x = np.arange(len(REG)); wdt = 0.26
    for j, (s, col, lab) in enumerate(((sd, GREY, "data"), (sr, INK, "real tracks"), (sw, BLUE, "W"))):
        ax.bar(x + (j - 1) * wdt, s, width=wdt, color=col, label=lab)
    sig = (sw - sr) / np.sqrt(sr * (1 - sr) / nobs)
    for xx, s_, z in zip(x, np.maximum(sr, sw), sig):
        ax.annotate(f"W−real {z:+.1f}σ", (xx, s_), xytext=(0, 4), textcoords="offset points", ha="center", fontsize=8, color=INK)
    ax.set_xticks(x); ax.set_xticklabels([n for n, _, _ in REG], color=INK); ax.set_ylabel("share of stars", color=INK)
    ax.set_title(f"{age:.0f} Gyr: stars per region (σ = data counting noise)", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=8)
    ax = axs[i, 2]
    ax.plot(vv, cd(pr) - cd(obs), color=INK, lw=2, label="real − data")
    ax.plot(vv, cd(pw) - cd(obs), color=BLUE, lw=2, label="W − data")
    ax.plot(vv, cd(pw) - cd(pr), color=BLUE, lw=1.4, ls="--", label="W − real")
    ax.axhline(0, color=MUTED, lw=0.8)
    for n, lo, hi in REG[1:]:
        ax.axvline(lo, color="#d3d1c7", lw=0.8)
    ax.set_xlabel("F606W", color=INK); ax.set_ylabel("cumulative fraction brighter than F606W, difference", color=INK)
    ks_r = Cr.stage3(pr[:nobs * 0 + len(pr)])["ks_statistic"] if False else None
    ax.set_title(f"{age:.0f} Gyr: cumulative magnitude distributions", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=8)
    out.append(f"{age:.0f} Gyr (mu {mu:.2f}, E {e:.3f}, real best KS {b.ks_statistic:.4f}): shares data / real / W: "
               + "; ".join(f"{n} {a:.4f} / {r_:.4f} / {w_:.4f} (W-real {z:+.1f} sd)" for (n, _, _), a, r_, w_, z in zip(REG, sd, sr, sw, sig))
               + f"; max |W-real| cumulative {np.max(np.abs(cd(pw) - cd(pr))):.4f}")
fig.suptitle(f"M30 set {run}: W minus the real tracks, same physics, same age, same distance and reddening, same everything else",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.98, top=0.95, bottom=0.04, hspace=0.3, wspace=0.25)
fig.savefig(f"{HERE}/scmd_wminusreal.png", dpi=110, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/scmd_wminusreal.txt", "w").write(txt + "\n"); print(txt)
