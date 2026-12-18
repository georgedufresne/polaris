#!/usr/bin/env python3
"""Figures for "is it the W age head?" (M30; the 25 sets that have both M30_WYM and M30_D4F, overlap25.runs).
Models: real DSEP4 tracks on the fine mass grid (M30_D4F; Monte Carlo on, Ying's Z, alexcoef/opalcoef2/cocoef 1.0,
52 masses), W Ying-matched (M30_WYM: same physics as far as W has it, age head v7), W production (M30_WVC: our Z, var
alexcoef), Ying's own isochrones; [W with age head v6 (iso_wym_v6) where it exists].
  fig 1  proof_fit.png        the fit: best KS per age (grid stage, Ying's box), sets passing a common KS cut, per-set best
                              age, and paired per-set best age W vs real tracks.
  fig 2  proof_isochrones.png the isochrones, same set / age / physics, Ying's colours (V&C at the set's composition):
                              one set's turnoff with the same masses marked; W - real and Ying - real for mass at fixed
                              M606, stars per 0.1 mag, colour at fixed M606.
    proof_figs.py -> proof_fit.png, proof_isochrones.png, proof_figs.txt"""
import glob, os, sys
import h5py, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; L = f"{E8}/lit_fits"; H = f"{L}/hypo"; F = f"{L}/fits"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, y_block                     # noqa: E402
from hypo_rescore import read_var                                     # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); INK, MUTED = "#1a1a1a", "#5f5e5a"
RUNS = [int(x) for x in open(f"{HERE}/overlap25.runs").read().split()]
C = {"real": "#1a1a1a", "W": "#257de0", "Wprod": "#9fc5f0", "Y": "#f47230", "Wv6": "#8e44ad"}
NAME = {"real": "real DSEP4 tracks, fine masses", "W": "W (Ying-matched), age head v7", "Wprod": "W production (our Z)",
        "Y": "Ying's isochrones", "Wv6": "W (Ying-matched), age head v6"}
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
CUT = 0.01126 + 3 * 0.00386                 # the production M30 null's mean + 3 sd: a common pass line for every model
out = []


def rows(kind):
    if kind == "real":
        fs = [f for r in RUNS for f in glob.glob(f"{F}/M30_D4F/units/{r}/*.ks.csv")]
        x = pd.concat([pd.read_csv(f, usecols=COLS) for f in fs])
    else:
        x = pd.read_csv(f"{F}/{dict(W='M30_WYM', Wprod='M30_WVC', Y='M30_yingiso')[kind]}/combined_2d_ks_results.csv", usecols=COLS)
    x = x[x.simulation_id.isin(RUNS) & x.distance_modulus.between(14.6 - 1e-6, 14.9 + 1e-6) & x.extinction_ebv.between(-1e-6, 0.1 + 1e-6)]
    return x.reset_index(drop=True)


# complete sets only (all 7 age chunks of the real-track grid done)
done = {r: len(glob.glob(f"{F}/M30_D4F/units/{r}/*.ks.csv")) for r in RUNS}
RUNS = [r for r in RUNS if done[r] >= 7]
out.append(f"sets with complete real-track grids: {len(RUNS)} of 25")
B = {}
for k in ("real", "W", "Wprod", "Y"):
    x = rows(k)
    B[k] = x.sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr"])
fig, axs = plt.subplots(1, 4, figsize=(19, 4.8))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
for k in ("real", "Y", "Wprod", "W"):
    b = B[k]; g = b.groupby("age_gyr")
    axs[0].plot(g.ks_statistic.min().index, g.ks_statistic.min().values, color=C[k], lw=2.4 if k == "real" else 1.8,
                ls="--" if k == "Wprod" else "-", label=NAME[k])
    axs[1].plot(g.ks_statistic.min().index, g.ks_statistic.apply(lambda s: int((s <= CUT).sum())).values, color=C[k], lw=2.4 if k == "real" else 1.8,
                ls="--" if k == "Wprod" else "-")
    best = b.drop_duplicates("simulation_id")
    axs[2].hist(best.age_gyr, bins=np.arange(9.95, 17.15, 0.5), histtype="step", lw=2, color=C[k], ls="--" if k == "Wprod" else "-")
    out.append(f"{NAME[k]:34s}: per-set best age median {best.age_gyr.median():.1f}, >= 14 Gyr {(best.age_gyr >= 14).mean():.2f}, "
               f"overall best KS {best.ks_statistic.min():.4f} at {best.iloc[0].age_gyr:.1f} Gyr")
pr = B["W"].drop_duplicates("simulation_id").set_index("simulation_id").join(B["real"].drop_duplicates("simulation_id").set_index("simulation_id"),
                                                                            lsuffix="_w", rsuffix="_r", how="inner")
axs[3].scatter(pr.age_gyr_r, pr.age_gyr_w, s=28, color=C["W"], lw=0)
axs[3].plot([10, 17], [10, 17], color=MUTED, ls="--", lw=1)
axs[0].axhline(CUT, color=MUTED, lw=0.8, ls=":"); axs[0].set_ylim(0.012, 0.045)
axs[0].set_ylabel("best KS in Ying's box", color=INK); axs[1].set_ylabel(f"sets with KS ≤ {CUT:.4f}", color=INK)
axs[2].set_ylabel("sets", color=INK); axs[3].set_ylabel("best age, W Ying-matched", color=INK)
for ax, xl, t in zip(axs, ("Age (Gyr)", "Age (Gyr)", "per-set best age (Gyr)", "best age, real tracks (Gyr)"),
                     ("fit quality by age (lower = better)", "sets that fit, by age", "each set's best age", "same set: W vs real tracks")):
    ax.set_xlabel(xl, color=INK); ax.set_title(t, fontsize=10, color=INK, loc="left")
axs[0].legend(frameon=False, fontsize=8)
fig.suptitle(f"M30, the same {len(RUNS)} physics sets, Ying's box, Ying's colours: real fine-mass tracks and Ying's isochrones fit best "
             "at 12–13 Gyr; W keeps improving to 16–17 Gyr", fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.99, top=0.84, bottom=0.13, wspace=0.27)
fig.savefig(f"{HERE}/proof_fit.png", dpi=125, facecolor="white")

# ---------------------------------------------------------------- fig 2: the isochrones
h5 = h5py.File(f"{E8}/zenodo/M30/M30_MC_iso.h5", "r")
G_MS = np.linspace(3.9, 6.0, 60); EDG = np.arange(1.0, 6.21, 0.1)


def load(kind, run, age, bc):
    if kind == "real":
        t, r = select_age(read_isochrones(f"/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/iso/{run}/isos/isochrones_example.txt"), age, True)
        if abs(t - age * 1e9) > 1e6:
            return None
        m, v, c = mags(r[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy(), bc)
    elif kind == "Y":
        m, v, c = y_block(h5, run, age)
    else:
        p = f"{HERE}/{'iso_wym' if kind == 'W' else 'iso_wym_v6'}/{run}/isos/isochrones_example.txt"
        if not os.path.exists(p):
            return None
        m, v, c = mags(w_block(p, age), bc)
    m, v, c = (np.asarray(a) for a in (m, v, c)); o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    tip = int(np.argmin(v)); return m[:tip + 1], v[:tip + 1], c[:tip + 1]


def ms_branch(iso):
    m, v, c = iso; i = int(np.argmin(np.where(m < 1.2, c, 9)))
    o = np.argsort(v[:i + 1]); return v[:i + 1][o], m[:i + 1][o], c[:i + 1][o]


def lf(iso):
    m, v, c = iso; mm = np.linspace(m[0], m[-1], 400000); h, _ = np.histogram(np.interp(mm, m, v), bins=EDG, weights=mm ** -0.8)
    return h / h.sum()


AGES = (12.0, 14.0, 16.0)
D = {k: {a: [] for a in AGES} for k in ("W", "Y", "Wv6")}
show = {}
for r in RUNS:
    vv = read_var(f"{HERE}/var_d4f/varfeh-231.{r}")
    p = f"{H}/t9/bc/bc_vcs_feh{round(vv['FeH'], 2):+.2f}_afe{round(vv['alphafe'], 2):+.2f}.npz"
    if not os.path.exists(p):                    # Ying's V&C + Sirianni table at this composition (his iso2.f routines)
        import subprocess
        subprocess.run([sys.executable, f"{H}/t9/make_vcs_bc.py", f"{round(vv['FeH'], 2):.2f}", f"{round(vv['alphafe'], 2):.2f}", p], check=True, capture_output=True)
    bc = BCTable(p)
    for a in AGES:
        R = load("real", r, a, bc)
        if R is None:
            continue
        vr, mr, cr = ms_branch(R); lr = lf(R)
        for k in ("W", "Y", "Wv6"):
            I = load(k, r, a, bc)
            if I is None:
                continue
            vk, mk, ck = ms_branch(I)
            D[k][a].append(dict(mass=np.interp(G_MS, vk, mk, left=np.nan, right=np.nan) - np.interp(G_MS, vr, mr, left=np.nan, right=np.nan),
                                col=np.interp(G_MS, vk, ck, left=np.nan, right=np.nan) - np.interp(G_MS, vr, cr, left=np.nan, right=np.nan),
                                lf=lf(I) / np.maximum(lr, 1e-12) - 1))
            if r == RUNS[0]:
                show.setdefault(a, {"real": R})[k] = I
fig = plt.figure(figsize=(19, 10.5)); gs = fig.add_gridspec(2, 4, width_ratios=[1.1, 1, 1, 1])
axc = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])]
for ax, a in zip(axc, (12.0, 16.0)):
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    S_ = show.get(a, {})
    if "real" not in S_:
        continue
    m, v, c = S_["real"]; i = int(np.argmin(np.where(m < 1.2, c, 9))); mto = m[i]
    marks = [round(mto - d, 3) for d in (0.06, 0.04, 0.03, 0.02, 0.01, 0.0)]
    for k in ("real", "Y", "W"):
        if k not in S_:
            continue
        mm, vv_, cc = S_[k]
        ax.plot(cc, vv_, color=C[k], lw=2.4 if k == "real" else 1.6, ls="--" if k == "Y" else "-", label=NAME[k])
        for M in marks:
            ax.plot(np.interp(M, mm, cc), np.interp(M, mm, vv_), marker="*", ms=12, color=C[k], mec="white", mew=0.6)
            if k == "real":
                ax.annotate(f"{M:.3f}", (np.interp(M, mm, cc), np.interp(M, mm, vv_)), xytext=(7, -3), textcoords="offset points", fontsize=8, color=MUTED)
    ax.set_xlim(c[i] - 0.03, c[i] + 0.08); ax.set_ylim(v[i] + 1.4, v[i] - 0.9)
    ax.set_xlabel("F606W − F814W (Ying's colours)", color=INK); ax.set_ylabel("M606", color=INK)
    ax.set_title(f"set {RUNS[0]}, {a:.0f} Gyr: stars = same stellar mass", fontsize=10, color=INK, loc="left")
axc[0].legend(frameon=False, fontsize=8, loc="lower left")
x_lf = 0.5 * (EDG[1:] + EDG[:-1])
panels = [(fig.add_subplot(gs[0, 1]), "mass", G_MS, "Δ mass at fixed M606 (Msun)", "mass at each magnitude, minus real tracks"),
          (fig.add_subplot(gs[0, 2]), "lf", x_lf, "stars per 0.1 mag: model / real − 1", "star counts (what the KS sees), vs real"),
          (fig.add_subplot(gs[0, 3]), "col", G_MS, "Δ colour at fixed M606", "colour at each magnitude, minus real tracks")]
for ax, q, x, yl, t in panels:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    for k, ls in (("W", "-"), ("Y", "--"), ("Wv6", ":")):
        for a, alpha in zip(AGES, (0.35, 0.65, 1.0)):
            y = np.array([d[q] for d in D[k][a]])
            if not len(y):
                continue
            ax.plot(x, np.nanmedian(y, axis=0), color=C[k], lw=1.8, ls=ls, alpha=alpha, label=f"{k} {a:.0f} Gyr" if q == "mass" else None)
    ax.axhline(0, color=MUTED, lw=0.8); ax.set_xlabel("M606", color=INK); ax.set_ylabel(yl, color=INK); ax.set_title(t, fontsize=10, color=INK, loc="left")
    if q == "lf":
        ax.set_ylim(-0.4, 0.4)
panels[0][0].legend(frameon=False, fontsize=7, ncol=3)
# summary numbers: W - real and Y - real, mass and LF in the turnoff (M606 3.4-4.4) and upper-MS (4.4-5.2) windows
for k in ("W", "Y", "Wv6"):
    for a in AGES:
        y = np.array([d["lf"] for d in D[k][a]])
        if not len(y):
            continue
        med = np.nanmedian(y, axis=0)
        to = np.nanmean(med[(x_lf >= 3.4) & (x_lf < 4.4)]); ms = np.nanmean(med[(x_lf >= 4.4) & (x_lf < 5.2)])
        mm = np.nanmedian(np.array([d["mass"] for d in D[k][a]]), axis=0)
        out.append(f"{k:4s} {a:4.0f} Gyr ({len(y)} sets): stars vs real, turnoff window {to:+.3f}, upper MS {ms:+.3f}; "
                   f"mass at fixed M606 {np.nanmin(mm):+.4f} .. {np.nanmax(mm):+.4f} Msun")
# bottom row: the same three, but the spread over sets at 16 Gyr for W (is it chaotic or systematic?)
for j, (q, x, yl) in enumerate((("mass", G_MS, "Δ mass (Msun), each set"), ("lf", x_lf, "model / real − 1, each set"), ("col", G_MS, "Δ colour, each set"))):
    ax = fig.add_subplot(gs[1, j + 1])
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    for d in D["W"][16.0]:
        ax.plot(x, d[q], color=C["W"], lw=0.8, alpha=0.5)
    ax.axhline(0, color=MUTED, lw=0.8); ax.set_xlabel("M606", color=INK); ax.set_ylabel(yl, color=INK)
    ax.set_title("W − real at 16 Gyr, every set (systematic or scatter?)", fontsize=10, color=INK, loc="left")
    if q == "lf":
        ax.set_ylim(-0.6, 0.6)
fig.suptitle("M30, same physics set and age, Ying's colours: W vs real fine-mass DSEP4 tracks (Ying's isochrones dashed). "
             "Same sequence, different mass at each point", fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.99, top=0.92, bottom=0.06, hspace=0.3, wspace=0.27)
fig.savefig(f"{HERE}/proof_isochrones.png", dpi=115, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/proof_figs.txt", "w").write(txt + "\n"); print(txt)
