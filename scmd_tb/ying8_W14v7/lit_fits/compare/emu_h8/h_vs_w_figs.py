#!/usr/bin/env python3
"""H vs W ext vs DSEP4 on M30, isochrones and sCMDs (2026-12-20; user: "do you have isochrone / sCMD comparisons for H vs
W ext vs dsep4 of examples that work well ... i wanna see how noisy the RGB actually is").
All three at Ying's Z, in Ying's (V&C) colours, with the M30_WVC setup, Ying's box, on the 60 fine-mass DSEP4 sets:
  H + v8      M30_H8S (gc_h8: the W ext + v8 backbone and masses, median of 32 independent H draws per point)
  W ext + v8  M30_W8S (gc_v8: W ext central prediction; its bootstrap may still be pending: then no p)
  DSEP4       M30_D4F (real Monte Carlo tracks, pyeep isochrones)
Examples: the 3 sets whose WORST model fits best near the published age (each model's lowest KS at 11.4-13.6 Gyr).
Figure h_vs_w_iso.png (one row per set): the three isochrones at H's cell (same set, age, mu and E for all) over the
fit stars; turnoff/SGB zoom; RGB zoom with H's points; residuals along the isochrone: H - W ext row by row (same EEPs
and masses) in colour and F606W, DSEP4 - W ext in colour at fixed F606W on the RGB, and as a scale the observed RGB
colour spread about the fiducial (1.4826 MAD per 0.25 mag).
Figure h_vs_w_scmd.png: each model's own best cell on that set (age 11.4-13.6), its sCMD (8 catalogues, subsampled to
the data count) over the data, whole window and SGB/RGB zoom.
    h_vs_w_figs.py -> h_vs_w_iso.png, h_vs_w_scmd.png, h_vs_w_figs.txt"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
from isochronetoolbox.scmd.model import select_age  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
INK, MUTED, GREY = "#1a1a1a", "#5f5e5a", "#b4b2a9"
MOD = [("H + v8 (32-draw median)", "M30_H8S", "#1f9e57"), ("W ext + v8 (central)", "M30_W8S", "#0b3f8a"), ("DSEP4 real tracks", "M30_D4F", INK)]
BOX, AW = ((14.6, 14.9), (0.0, 0.10)), (11.4, 13.6)
SETS = [int(r) for r in open("/dartfs-hpc/scratch/f007058/emul_W14/gc_h8/sets60.runs").read().split()]
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
X, NULL, CTX, SET = {}, {}, {}, {}
for lab, f, col in MOD:
    d = f"{LF}/{f}_refined"
    x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
    L = {int(k): v for k, v in json.load(open(f"{d}/age_limits.json")).items()}
    X[lab] = x[x.simulation_id.isin(SETS) & (x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6) & x.age_gyr.between(*AW)
               & x.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6) & x.extinction_ebv.between(BOX[1][0] - 1e-6, BOX[1][1] + 1e-6)]
    NULL[lab] = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv").ks_statistic.values if os.path.exists(f"{d}/bootstrap_2d_ks_results.csv") else None
    js = json.load(open(f"{d}/setup.json")); SET[lab] = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
    CTX[lab] = context(SET[lab])
best = {lab: X[lab].loc[X[lab].groupby("simulation_id").ks_statistic.idxmin()].set_index("simulation_id") for lab, _, _ in MOD}
worst = pd.concat([best[lab].ks_statistic.rename(lab) for lab, _, _ in MOD], axis=1).dropna().max(axis=1).sort_values()
PICK = [int(r) for r in worst.index[:3]]
S0, C0 = SET[MOD[0][0]], CTX[MOD[0][0]]
obs = C0.obs3; sgb = S0.sgb_v; (cw0, cw1), (v0, v1) = S0.ks_window
fid = pd.read_csv(S0.fiducial); fo = np.argsort(fid["v"].values)
res = obs[:, 0] - np.interp(obs[:, 1], fid["v"].values[fo], fid["vi"].values[fo])
mb = np.arange(v0, sgb - 0.4 + 1e-6, 0.25)
obs_sd = [(0.5 * (a + b), 1.4826 * np.median(np.abs(res[(obs[:, 1] >= a) & (obs[:, 1] < b)] - np.median(res[(obs[:, 1] >= a) & (obs[:, 1] < b)]))))
          for a, b in zip(mb[:-1], mb[1:]) if np.sum((obs[:, 1] >= a) & (obs[:, 1] < b)) > 20]
out = [f"M30, Ying's box, ages {AW[0]}-{AW[1]} Gyr; example sets = lowest worst-model KS: " + ", ".join(f"{r} ({worst[r]:.4f})" for r in PICK),
       "observed RGB colour spread about the fiducial (1.4826 MAD, mag): " + ", ".join(f"F606W {m:.2f}: {s:.4f}" for m, s in obs_sd)]


def iso(lab, run, age, mu, E):
    ctx, S = CTX[lab], SET[lab]
    _, rr = select_age(ctx.isochrones(run), age, S.exact_age)
    rr = rr.sort_values("EEP"); am = ctx.absolute(rr)
    return pd.DataFrame({"eep": rr["EEP"].values, "mass": rr["initial_mass"].values, "v": am["F606W"] + mu, "c": am["F606W"] - am["F814W"] + E})


def pstr(lab, ks):
    n = NULL[lab]
    return f"KS {ks:.4f}, p {np.mean(n >= ks):.2f}" if n is not None else f"KS {ks:.4f} (bootstrap pending)"


figI, AI = plt.subplots(3, 4, figsize=(23, 17), gridspec_kw=dict(width_ratios=[1.0, 1.0, 1.0, 1.3]))
figS, AS = plt.subplots(3, 6, figsize=(26, 16))
rng = np.random.default_rng(1)
for i, run in enumerate(PICK):
    h = best[MOD[0][0]].loc[run]; age, mu, E = float(h.age_gyr), float(h.distance_modulus), float(h.extinction_ebv)
    I = {lab: iso(lab, run, age, mu, E) for lab, _, _ in MOD}
    a0, a1, a2, a3 = AI[i]
    for ax in AI[i]:
        ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    for ax in (a0, a1, a2):
        ax.scatter(obs[:, 0], obs[:, 1], s=1.5 if ax is a0 else 3, color=GREY, lw=0, zorder=0)
        for lab, f, col in MOD:
            t = I[lab]; t = t[t.v.between(v0 - 0.5, v1 + 0.5)]
            ax.plot(t.c, t.v, color=col, lw=1.0 if ax is a2 else 1.4, label=lab if ax is a0 else None, zorder=2)
            if ax is a2 and lab.startswith("H"):
                ax.plot(t.c, t.v, ".", color=col, ms=2.5, zorder=3)
    a0.set_xlim(np.percentile(obs[:, 0], 0.5) - 0.03, np.percentile(obs[:, 0], 99.5) + 0.03); a0.set_ylim(v1 + 0.05, v0 - 0.05)
    tw = I[MOD[1][0]]; k = int(np.argmin(np.where(tw.v > sgb - 0.3, tw.c, 9))); toc = tw.c.values[k]
    a1.set_xlim(toc - 0.05, toc + 0.15); a1.set_ylim(sgb + 1.0, sgb - 0.6)
    rg = tw[(tw.v < sgb - 0.4) & (tw.v > v0)]
    a2.set_xlim(rg.c.min() - 0.03, rg.c.max() + 0.03); a2.set_ylim(sgb - 0.3, v0 - 0.05)
    a0.set_title(f"set {run}: all three at H's best cell {age:.1f} Gyr, μ {mu:.2f}, E {E:.3f}", fontsize=10, color=INK, loc="left")
    a1.set_title("turnoff and subgiant branch", fontsize=10, color=INK, loc="left")
    a2.set_title("red giant branch (H's points shown)", fontsize=10, color=INK, loc="left")
    if i == 0:
        a0.legend(frameon=False, fontsize=9, loc="lower left")
    for ax in (a0, a1, a2):
        ax.set_xlabel("F606W − F814W", color=INK, fontsize=9)
    a0.set_ylabel("F606W", color=INK)
    # residuals: H - W ext row by row (same EEPs and masses), DSEP4 - W ext at fixed F606W on the RGB
    th, tw = I[MOD[0][0]], I[MOD[1][0]]
    j = th.merge(tw, on="eep", suffixes=("_h", "_w"))
    j = j[(j.v_w <= sgb + 1.0) & (j.v_w >= v0 - 0.2)]
    post = j[j.eep >= j.eep.values[np.argmin(np.where(j.v_w > sgb - 0.3, j.c_w, 9))]]
    a3.plot(post.v_w, (post.c_h - post.c_w) * 1e3, ".", ms=2.5, color=MOD[0][2], label="H − W ext, colour (same EEP and mass)")
    a3.plot(post.v_w, (post.v_h - post.v_w) * 1e3, ".", ms=2.5, color="#8fd1a9", label="H − W ext, F606W (same EEP and mass)")
    td = I[MOD[2][0]]; rd = td[(td.v < sgb - 0.4) & (td.v > v0 - 0.2)].sort_values("v"); rw = tw[(tw.v < sgb - 0.4) & (tw.v > v0 - 0.2)].sort_values("v")
    vv = np.linspace(max(rd.v.min(), rw.v.min()), min(rd.v.max(), rw.v.max()), 200)
    a3.plot(vv, (np.interp(vv, rd.v, rd.c) - np.interp(vv, rw.v, rw.c)) * 1e3, color=INK, lw=1.5, label="DSEP4 − W ext, colour at fixed F606W (RGB)")
    m_, s_ = np.array(obs_sd).T
    a3.fill_between(m_, -s_ * 1e3, s_ * 1e3, color="#e6e5e1", lw=0, zorder=0, label="observed RGB colour spread (±1σ about the fiducial)")
    a3.axhline(0, color=MUTED, lw=0.8); a3.axvline(sgb, color=MUTED, lw=0.6, ls=":")
    a3.set_xlim(v0 - 0.2, sgb + 1.0); a3.set_ylim(-25, 25)
    a3.set_xlabel("F606W (W ext isochrone)   ← RGB | SGB (dotted) | turnoff →", color=INK, fontsize=9); a3.set_ylabel("difference (mmag)", color=INK)
    rgb = post[post.v_w < sgb - 0.4]
    jit = lambda y: np.sqrt(np.mean((np.diff(y, 2) / 2) ** 2)) * 1e3
    a3.set_title(f"residuals along the isochrone; H jitter on the RGB: colour {jit(rgb.c_h.values):.2f}, F606W {jit(rgb.v_h.values):.2f} mmag "
                 f"(W ext {jit(rgb.c_w.values):.2f}, {jit(rgb.v_w.values):.2f})", fontsize=9.5, color=INK, loc="left")
    if i == 0:
        a3.legend(frameon=False, fontsize=8, loc="lower left")
    out.append(f"set {run} (H cell {age:.1f} Gyr, mu {mu:.2f}, E {E:.3f}): RGB point-to-point jitter (rms 2nd diff/2): "
               f"H colour {jit(rgb.c_h.values):.2f} mmag, F606W {jit(rgb.v_h.values):.2f}; W ext {jit(rgb.c_w.values):.2f}, {jit(rgb.v_w.values):.2f}; "
               f"H - W ext on the RGB: colour median {np.median(rgb.c_h - rgb.c_w) * 1e3:+.2f} mmag (rms {np.std(rgb.c_h - rgb.c_w) * 1e3:.2f})")
    # sCMDs: each model's own best cell on this set
    for k, (lab, f, col) in enumerate(MOD):
        r = best[lab].loc[run]; ag, m2, e2, ks = float(r.age_gyr), float(r.distance_modulus), float(r.extinction_ebv), float(r.ks_statistic)
        ctx, S = CTX[lab], SET[lab]
        _, make = ctx.model(run, ag)
        cats = [make(np.random.RandomState(S.crn_seed + q), m2, e2) for q in range(8)]
        p = ctx.points(np.vstack([c for c in cats if c is not None])); p = p[_window(p, S.ks_window)]
        p = p[rng.choice(len(p), min(len(p), len(obs)), replace=False)]
        out.append(f"  {lab:26s} best cell on set {run}: {ag:.1f} Gyr, mu {m2:.2f}, E {e2:.3f}, {pstr(lab, ks)}")
        for zz, ax in enumerate((AS[i, 2 * k], AS[i, 2 * k + 1])):
            ax.scatter(obs[:, 0], obs[:, 1], s=1.4 if zz == 0 else 3, color=GREY, lw=0)
            ax.scatter(p[:, 0], p[:, 1], s=1.4 if zz == 0 else 3, color=col, lw=0, alpha=0.45)
            ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=8)
            ax.set_xlabel("F606W − F814W", color=INK, fontsize=8)
        AS[i, 2 * k].set_xlim(np.percentile(obs[:, 0], 0.5) - 0.03, np.percentile(obs[:, 0], 99.5) + 0.03); AS[i, 2 * k].set_ylim(v1 + 0.05, v0 - 0.05)
        AS[i, 2 * k + 1].set_xlim(toc - 0.04, rg.c.max() + 0.05); AS[i, 2 * k + 1].set_ylim(sgb + 0.6, v0 - 0.05)
        AS[i, 2 * k].set_title(f"set {run}, {lab}\n{ag:.1f} Gyr, μ {m2:.2f}, E {e2:.3f}, {pstr(lab, ks)}", fontsize=8.5, color=col, loc="left")
        AS[i, 2 * k + 1].set_title("SGB and RGB zoom", fontsize=8.5, color=col, loc="left")
    AS[i, 0].set_ylabel("F606W", color=INK)
figI.suptitle("M30: H (median of 32 draws per point) vs W ext (central) vs DSEP4 real tracks, same physics set, Ying's Z and colours",
              fontsize=13, color=INK, x=0.01, ha="left")
figI.text(0.01, 0.005, "H and W ext share the backbone (EEPs and masses); grey: the 8441 fit stars. Example sets: the 3 whose worst model "
          "fits best at 11.4-13.6 Gyr in Ying's box.", fontsize=8.5, color=MUTED)
figI.subplots_adjust(left=0.04, right=0.99, top=0.95, bottom=0.04, hspace=0.28, wspace=0.18)
figI.savefig(f"{HERE}/h_vs_w_iso.png", dpi=95, facecolor="white")
figS.suptitle("M30: each model's best sCMD on the example sets (colour) over the fit stars (grey); H, W ext, DSEP4 from left to right",
              fontsize=13, color=INK, x=0.01, ha="left")
figS.text(0.01, 0.005, "sCMDs from the frozen production code with each fit's setup (ASTs, binaries, ridge cut), 8 catalogues subsampled "
          "to the data count.", fontsize=8.5, color=MUTED)
figS.subplots_adjust(left=0.035, right=0.99, top=0.93, bottom=0.04, hspace=0.3, wspace=0.15)
figS.savefig(f"{HERE}/h_vs_w_scmd.png", dpi=90, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/h_vs_w_figs.txt", "w").write(txt + "\n"); print(txt)
