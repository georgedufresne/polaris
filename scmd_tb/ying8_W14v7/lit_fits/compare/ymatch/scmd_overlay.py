#!/usr/bin/env python3
"""The populated synthetic CMDs over each other: W (Ying-matched, M30_WYM setup) and the real fine-mass DSEP4 tracks (M30_D4F
setup), same physics set, made by the frozen production code (artificial-star errors, completeness, binaries, IMF, ridge
cut) at each model's own best cell in Ying's box (grid stage), plus W at the real tracks' best age (its own best mu, E there),
over the observed M30 fit stars.
Set: one whose best age differs between the models (W >= 15.5 Gyr, real <= 13.5 Gyr), with a complete real-track grid.
Real-track isochrones are used only at ages <= 14 Gyr (pyeep is accurate there; above it misses its own tracks).
  row 1  data (grey) with the real sCMD; data with the W sCMD; both sCMDs as density contours (TO / SGB zoom)
  row 2  where the two differ (W minus real, star density); share of stars per CMD region: data / real / W;
         cumulative F606W distribution minus the data's (the 1D view of what the KS compares)
    scmd_overlay.py [RUN] -> scmd_overlay.png, scmd_overlay.txt"""
import glob, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); F = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
INK, MUTED, BLUE = "#1a1a1a", "#5f5e5a", "#257de0"
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
box = lambda x: x[x.distance_modulus.between(14.6 - 1e-6, 14.9 + 1e-6) & x.extinction_ebv.between(-1e-6, 0.1 + 1e-6)]
W = box(pd.read_csv(f"{F}/M30_WYM/combined_2d_ks_results.csv", usecols=COLS))
overlap = [int(x) for x in open(f"{HERE}/overlap25.runs").read().split()]
R = {}
for r in overlap:
    fs = glob.glob(f"{F}/M30_D4F/units/{r}/*.ks.csv")
    if len(fs) >= 7:
        R[r] = box(pd.concat([pd.read_csv(f, usecols=COLS) for f in fs]))
best = lambda x, amax=99: x[x.age_gyr <= amax + 1e-6].sort_values("ks_statistic").iloc[0]
if len(sys.argv) > 1:
    run = int(sys.argv[1])
else:
    cand = []
    for r, x in R.items():
        bw, br = best(W[W.simulation_id == r]), best(x, 14.0)
        if bw.age_gyr >= 15.5 and br.age_gyr <= 13.5:
            cand.append((bw.ks_statistic + br.ks_statistic, r))
    run = sorted(cand)[0][1]
bw = best(W[W.simulation_id == run]); br = best(R[run], 14.0)
w_at_r = best(W[(W.simulation_id == run) & ((W.age_gyr - br.age_gyr).abs() < 1e-6)])
out = [f"set {run}: real tracks best {br.age_gyr:.1f} Gyr mu {br.distance_modulus:.2f} E {br.extinction_ebv:.3f} KS {br.ks_statistic:.4f}; "
       f"W best {bw.age_gyr:.1f} Gyr mu {bw.distance_modulus:.2f} E {bw.extinction_ebv:.3f} KS {bw.ks_statistic:.4f}; "
       f"W at {br.age_gyr:.1f} Gyr: mu {w_at_r.distance_modulus:.2f} E {w_at_r.extinction_ebv:.3f} KS {w_at_r.ks_statistic:.4f}"]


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
obs = Cr.obs3                                            # the observed fit stars in the KS window (same data for both)
P = {"real": big(Sr, Cr, br.age_gyr, br.distance_modulus, br.extinction_ebv),
     "W": big(Sw, Cw, bw.age_gyr, bw.distance_modulus, bw.extinction_ebv),
     "W_same_age": big(Sw, Cw, w_at_r.age_gyr, w_at_r.distance_modulus, w_at_r.extinction_ebv)}
sgb = Sr.sgb_v
REG = [("lower RGB", -9, sgb - 0.4), ("SGB", sgb - 0.4, sgb + 0.15), ("turnoff", sgb + 0.15, sgb + 0.95),
       ("upper MS", sgb + 0.95, sgb + 1.55), ("lower MS", sgb + 1.55, 99)]
share = lambda p: np.array([np.mean((p[:, 1] >= lo) & (p[:, 1] < hi)) for _, lo, hi in REG])
sh = {"data": share(obs), **{k: share(v) for k, v in P.items()}}
for k, v in sh.items():
    out.append(f"{k:11s} " + "  ".join(f"{n} {x:.4f}" for (n, _, _), x in zip(REG, v)))
for k in ("real", "W", "W_same_age"):
    z = (sh["data"] - sh[k]) / np.sqrt(sh[k] * (1 - sh[k]) / len(obs))
    out.append(f"{k:11s} data - model in sd: " + "  ".join(f"{n} {x:+.1f}" for (n, _, _), x in zip(REG, z)))

LAB = {"real": f"real tracks, {br.age_gyr:.1f} Gyr (μ {br.distance_modulus:.2f}, E {br.extinction_ebv:.3f})",
       "W": f"W, {bw.age_gyr:.1f} Gyr (μ {bw.distance_modulus:.2f}, E {bw.extinction_ebv:.3f})",
       "W_same_age": f"W, {w_at_r.age_gyr:.1f} Gyr (μ {w_at_r.distance_modulus:.2f}, E {w_at_r.extinction_ebv:.3f})"}
CC = {"real": INK, "W": BLUE, "W_same_age": "#9fc5f0"}
fig, axs = plt.subplots(2, 3, figsize=(19, 12.5))
for ax in axs.flat:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
xl, yl = (0.40, 0.80), (20.0, 16.6)
for ax, k in ((axs[0, 0], "real"), (axs[0, 1], "W")):
    ax.scatter(obs[:, 0], obs[:, 1], s=2, color="#b4b2a9", lw=0, label="M30 data (fit stars)")
    q = P[k][np.random.default_rng(0).choice(len(P[k]), min(len(P[k]), 9000), replace=False)]
    ax.scatter(q[:, 0], q[:, 1], s=1.5, color=CC[k], lw=0, alpha=0.5, label=LAB[k] + " sCMD")
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK)
    ax.set_title(f"data and the {'real-track' if k == 'real' else 'W'} sCMD (each at its own best cell)", fontsize=10, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="lower left", markerscale=4)
ax = axs[0, 2]
xb, yb = np.arange(0.40, 0.80, 0.006), np.arange(16.6, 20.0, 0.04)
for k, ls in (("real", "-"), ("W", "-"), ("W_same_age", "--")):
    h, _, _ = np.histogram2d(P[k][:, 0], P[k][:, 1], bins=(xb, yb)); h = h / h.sum()
    ax.contour(0.5 * (xb[1:] + xb[:-1]), 0.5 * (yb[1:] + yb[:-1]), h.T, levels=np.quantile(h[h > 0], [0.5, 0.8, 0.95]),
               colors=CC[k], linewidths=1.2, linestyles=ls)
    ax.plot([], [], color=CC[k], ls=ls, label=LAB[k])
ho, _, _ = np.histogram2d(obs[:, 0], obs[:, 1], bins=(xb, yb))
ax.scatter(obs[:, 0], obs[:, 1], s=1, color="#d3d1c7", lw=0, zorder=0)
ax.set_xlim(0.42, 0.72); ax.set_ylim(19.6, 16.8); ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK)
ax.set_title("both sCMDs over each other (density contours), turnoff and subgiant branch", fontsize=10, color=INK, loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower left")
ax = axs[1, 0]
hw, _, _ = np.histogram2d(P["W"][:, 0], P["W"][:, 1], bins=(xb, yb)); hr, _, _ = np.histogram2d(P["real"][:, 0], P["real"][:, 1], bins=(xb, yb))
d = (hw / hw.sum() - hr / hr.sum()) * len(obs)            # in units of data stars per pixel
lim = np.nanpercentile(np.abs(d[d != 0]), 99)
im = ax.pcolormesh(xb, yb, d.T, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="flat")
ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK)
fig.colorbar(im, ax=ax, label="W − real, data stars per pixel")
ax.set_title("where they differ (red: more stars in W, blue: more in real)", fontsize=10, color=INK, loc="left")
ax = axs[1, 1]
x = np.arange(len(REG)); wdt = 0.2
for j, (k, col) in enumerate((("data", "#b4b2a9"), ("real", INK), ("W", BLUE), ("W_same_age", "#9fc5f0"))):
    ax.bar(x + (j - 1.5) * wdt, sh[k], width=wdt, color=col, label={"data": "data", **LAB}[k] if k != "data" else "data")
ax.set_xticks(x); ax.set_xticklabels([n for n, _, _ in REG], color=INK); ax.set_ylabel("share of stars", color=INK)
ax.set_title("how many stars in each part of the CMD", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=7)
ax = axs[1, 2]
vv = np.linspace(16.0, 20.0, 400)
cd = lambda p: np.searchsorted(np.sort(p[:, 1]), vv) / len(p)
for k in ("real", "W", "W_same_age"):
    ax.plot(vv, cd(P[k]) - cd(obs), color=CC[k], lw=2, ls="--" if k == "W_same_age" else "-", label=LAB[k])
ax.axhline(0, color=MUTED, lw=0.8)
for n, lo, hi in REG[1:]:
    ax.axvline(lo, color="#d3d1c7", lw=0.8)
ax.set_xlabel("F606W", color=INK); ax.set_ylabel("cumulative fraction brighter than F606W: model − data", color=INK)
ax.set_title("the 1D view of what the KS compares (zero = matches the data)", fontsize=10, color=INK, loc="left")
ax.legend(frameon=False, fontsize=8)
fig.suptitle(f"M30 set {run}: the real-track and W synthetic CMDs (same physics) against the data. The two best fits sit at different "
             f"ages, distances and reddenings but look almost the same", fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.98, top=0.93, bottom=0.06, hspace=0.27, wspace=0.22)
fig.savefig(f"{HERE}/scmd_overlay.png", dpi=115, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/scmd_overlay.txt", "w").write(txt + "\n"); print(txt)
