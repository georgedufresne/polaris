#!/usr/bin/env python3
"""Old vs young, emulated vs real: for M30 and M15, on the physics sets the three models share (M30: the 60 fine-mass
DSEP4 sets; M15: the 500 DSEP4 Monte Carlo sets), same data, cuts, box and pipeline, five cells:
  W old         W's best cell at old ages (>= OLD)
  W young       W's best cell within 0.5 Gyr of the published age (Ying et al. 2025)
  DSEP4 best    the real tracks' best cell
  W at DSEP4's  W on the DSEP4 best cell's set and age (its own best mu, E there): the emulator alone
  Ying best     Ying's isochrones' best cell
Figure 1 (why_old_iso_<CL>.png): the isochrones themselves in the observed plane (each shifted by its own mu and E,
reddening "evi": colour + E, F606W + mu) over the fit stars, a turnoff/subgiant zoom with masses marked, and apparent
F606W against mass from each isochrone's turnoff (the slope sets how many stars land at each magnitude).
Figure 2 (why_old_scmd_<CL>.png): each cell's sCMD (8 catalogues from the frozen production code and the fit's own
setup) against the data: Hess residual maps, the luminosity function ratio, and the cumulative F606W difference.
Every cell's implied true modulus mu0 = mu - 2.68 E is shown next to the literature prior (lit_boxes).
Figure 3 (why_old_overlay_<CL>.png, 2026-12-18): each cell's sCMD drawn over the fit stars (model points subsampled to the
data count), whole window and turnoff/subgiant zoom: the distribution the 2D KS compares, not the isochrone line.
    why_old_cmds.py -> why_old_iso_<CL>.png, why_old_scmd_<CL>.png, why_old_overlay_<CL>.png, why_old_cmds.txt"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup, context  # noqa: E402
from isochronetoolbox.scmd.pipeline import _window  # noqa: E402
from isochronetoolbox.scmd.model import select_age  # noqa: E402
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits")
import posterior_lit as PL  # noqa: E402
S0 = "/dartfs-hpc/scratch/f007058/scmd_tb"; LF = f"{S0}/ying8_W14v7/lit_fits/fits"; HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, GREY = "#1a1a1a", "#5f5e5a", "#b4b2a9"
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
R = PL.R
CASES = {
    "M30": dict(box=((14.6, 14.9), (0.0, 0.10)), pub=12.57, old=15.0, sets=f"{LF}/M30_D4F.runs_ok",
                note="all three in Ying's (V&C) colours; DSEP4 = fine-mass real tracks (pyeep isochrones)",
                models={"W": (f"{LF}/M30_WVC_refined", f"{LF}/M30_WVC_refined/age_limits.json"),
                        "DSEP4": (f"{LF}/M30_D4F_refined", f"{LF}/M30_D4F.age_limits.json"),
                        "Ying": (f"{LF}/M30_yingiso_refined", f"{LF}/M30_yingiso_refined/age_limits.json")}),
    "M15": dict(box=((15.3, 15.6), (0.0, 0.12)), pub=13.39, old=14.5, sets=f"{S0}/m15_final_mc/runs.txt",
                note="W and DSEP4 in MIST colours, Ying's isochrones in his own; DSEP4 grid stops at 15 Gyr",
                models={"W": (f"{S0}/m15_final_W14v7_1000_refined", f"{S0}/m15_final_W14v7_1000/m15_age_limits.json"),
                        "DSEP4": (f"{S0}/m15_final_mc_refined", f"{S0}/m15_final_mc/m15_age_limits_d4mc.json"),
                        "Ying": (f"{S0}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json")}),
}
PICKS = [("W old", "W", "#1f5fbf", "-"), ("W young", "W", "#8ab8ee", "-"), ("DSEP4 best", "DSEP4", INK, "-"),
         ("W at DSEP4's set and age", "W", "#1f5fbf", (0, (4, 2))), ("Ying best", "Ying", "#f47230", "-")]


def rows(d, lim, sets, box):
    x = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=COLS)
    if lim and os.path.exists(lim):
        L = {int(k): v for k, v in json.load(open(lim)).items()}; x = x[x.age_gyr < x.simulation_id.map(L).fillna(99) - 1e-6]
    return x[x.simulation_id.isin(sets) & x.distance_modulus.between(box[0][0] - 1e-6, box[0][1] + 1e-6)
             & x.extinction_ebv.between(box[1][0] - 1e-6, box[1][1] + 1e-6)]


out = []
for cl, c in CASES.items():
    sets = [int(r) for r in open(c["sets"]).read().split()]
    pr = PL.prior_of(cl)
    X, NULL, CTX, SET = {}, {}, {}, {}
    for m, (d, lim) in c["models"].items():
        X[m] = rows(d, lim, sets, c["box"]); NULL[m] = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv").ks_statistic.values
        js = json.load(open(f"{d}/setup.json")); SET[m] = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
        assert SET[m].reddening == "evi"
        CTX[m] = context(SET[m])
    best = lambda x: x.loc[x.ks_statistic.idxmin()]
    W, D = X["W"], X["DSEP4"]
    db = best(D)
    wd = W[W.simulation_id == db.simulation_id]; wd = wd[np.isclose(wd.age_gyr, wd.age_gyr.iloc[(wd.age_gyr - db.age_gyr).abs().argmin()])]
    cells = {"W old": best(W[W.age_gyr >= c["old"]]), "W young": best(W[(W.age_gyr - c["pub"]).abs() <= 0.5 + 1e-6]),
             "DSEP4 best": db, "W at DSEP4's set and age": best(wd), "Ying best": best(X["Ying"])}
    obs = CTX["W"].obs3; sgb = SET["W"].sgb_v
    out.append(f"===== {cl} ({c['note']}); literature mu0 {pr['mu0']:.3f} +- {pr['mu0_sd']:.3f}, E68 {pr['E68']:.3f} +- {pr['E68_sd']:.3f}; Ying 2025 {c['pub']}")
    info, iso, scmd = {}, {}, {}
    for lab, m, col, ls in PICKS:
        r = cells[lab]; run, age, mu, E, ks = int(r.simulation_id), float(r.age_gyr), float(r.distance_modulus), float(r.extinction_ebv), float(r.ks_statistic)
        nl = NULL[m]; p = float(np.mean(nl >= ks)); z = (ks - nl.mean()) / nl.std(); mu0 = mu - R * E
        info[lab] = dict(run=run, age=age, mu=mu, E=E, ks=ks, p=p, z=z, mu0=mu0)
        out.append(f"  {lab:26s}: set {run} {age:5.1f} Gyr  mu {mu:.3f} E {E:.3f} (mu0 {mu0:.3f}, {(mu0 - pr['mu0']) / pr['mu0_sd']:+.1f} sd from lit; "
                   f"E {(E - pr['E68']) / pr['E68_sd']:+.1f} sd)  KS {ks:.4f} z {z:+.2f} p {p:.2f}")
        ctx, S = CTX[m], SET[m]
        _, rr = select_age(ctx.isochrones(run), age, S.exact_age)
        am = ctx.absolute(rr)
        iso[lab] = pd.DataFrame({"mass": rr["initial_mass"].values, "v": am["F606W"] + mu, "c": am["F606W"] - am["F814W"] + E})
        _, make = ctx.model(run, age)
        cats = [make(np.random.RandomState(S.crn_seed + k), mu, E) for k in range(8)]
        q = ctx.points(np.vstack([cc for cc in cats if cc is not None])); scmd[lab] = q[_window(q, S.ks_window)]
    lab_of = lambda lab: (f"{lab}: set {info[lab]['run']}, {info[lab]['age']:.1f} Gyr, μ {info[lab]['mu']:.2f}, E {info[lab]['E']:.3f} "
                          f"(μ0 {info[lab]['mu0']:.2f}), KS {info[lab]['ks']:.4f}, p {info[lab]['p']:.2f}")

    # ---------------- figure 1: isochrones
    fig, axs = plt.subplots(1, 3, figsize=(19, 7.2), gridspec_kw=dict(width_ratios=[1, 1, 1]))
    for ax in axs:
        ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    (c0, c1), (v0, v1) = SET["W"].ks_window
    for ax in axs[:2]:
        ax.scatter(obs[:, 0], obs[:, 1], s=1.5, color=GREY, lw=0, zorder=0)
    for lab, m, col, ls in PICKS:
        t = iso[lab]; t = t[t.v.between(v0 - 0.3, v1 + 0.3)]
        k = int(np.argmin(np.where(t.v > sgb - 0.3, t.c, 9)))                  # turnoff: bluest point below the SGB
        mto = t.mass.values[k]
        for ax in axs[:2]:
            ax.plot(t.c, t.v, color=col, ls=ls, lw=1.8, label=lab_of(lab) if ax is axs[0] else None)
        dm = np.array([-0.08, -0.06, -0.04, -0.02, 0.0])
        ms = t.mass.values[t.v.values > sgb - 0.3]
        for d_ in dm:
            j = np.argmin(np.abs(t.mass.values - (mto + d_)) + np.where(t.v.values > sgb - 0.3, 0, 9))
            axs[1].plot(t.c.values[j], t.v.values[j], marker="*", ms=10 if d_ == 0 else 7, color=col, mec="white", mew=0.6, zorder=5)
        u = t[t.mass <= mto + 0.004]
        axs[2].plot(u.mass - mto, u.v, color=col, ls=ls, lw=1.8)
    axs[0].set_xlim(np.percentile(obs[:, 0], 0.5) - 0.03, np.percentile(obs[:, 0], 99.5) + 0.03); axs[0].set_ylim(v1 + 0.1, v0 - 0.1)
    to_c = np.median([iso[l].c.values[np.argmin(np.where(iso[l].v > sgb - 0.3, iso[l].c, 9))] for l in iso])
    axs[1].set_xlim(to_c - 0.06, to_c + 0.17); axs[1].set_ylim(sgb + 1.3, sgb - 0.7)
    axs[2].set_xlim(-0.16, 0.006); axs[2].set_ylim(sgb + 2.0, sgb - 0.9)
    axs[0].set_title("isochrones at each cell's own μ and E, over the fit stars", fontsize=10, color=INK, loc="left")
    axs[1].set_title("turnoff and subgiant branch; stars: turnoff mass and −0.02, −0.04, −0.06, −0.08 Msun", fontsize=10, color=INK, loc="left")
    axs[2].set_title("apparent F606W vs mass below each isochrone's turnoff", fontsize=10, color=INK, loc="left")
    for ax in axs[:2]:
        ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK)
    axs[2].set_xlabel("initial mass − turnoff mass (Msun)", color=INK); axs[2].set_ylabel("F606W", color=INK)
    axs[0].legend(frameon=False, fontsize=7.5, loc="lower left", bbox_to_anchor=(0.0, -0.42), ncol=1)
    fig.suptitle(f"{cl}: old vs young W isochrones, the best real-track (DSEP4) and Ying isochrones; same sets, data and box "
                 f"(Ying 2025: {c['pub']} Gyr; literature μ0 {pr['mu0']:.2f} ± {pr['mu0_sd']:.2f})", fontsize=12, color=INK, x=0.01, ha="left")
    fig.text(0.01, 0.01, c["note"], fontsize=8, color=MUTED)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.9, bottom=0.3, wspace=0.22)
    fig.savefig(f"{HERE}/why_old_iso_{cl}.png", dpi=115, facecolor="white"); plt.close(fig)

    # ---------------- figure 2: sCMDs vs data
    fig = plt.figure(figsize=(20, 10.5)); gs = GridSpec(2, 5, figure=fig, height_ratios=[1.25, 1], hspace=0.32, wspace=0.12)
    cb = np.arange(np.percentile(obs[:, 0], 0.5) - 0.02, np.percentile(obs[:, 0], 99.5) + 0.02, 0.012)
    vb = np.arange(v0, v1 + 1e-6, 0.1)
    Hd, _, _ = np.histogram2d(obs[:, 0], obs[:, 1], bins=(cb, vb))
    for i, (lab, m, col, ls) in enumerate(PICKS):
        ax = fig.add_subplot(gs[0, i]); q = scmd[lab]
        Hm, _, _ = np.histogram2d(q[:, 0], q[:, 1], bins=(cb, vb)); Hm = Hm * len(obs) / len(q)
        zz = (Hm - Hd) / np.sqrt(np.maximum(Hd + Hm * len(obs) / len(q), 1.0))
        zz[(Hd == 0) & (Hm < 0.5)] = np.nan
        im = ax.pcolormesh(cb, vb, zz.T, cmap="RdBu_r", vmin=-4, vmax=4, shading="flat")
        ax.set_ylim(v1, v0); ax.set_xlim(cb[0], cb[-1]); ax.tick_params(colors=MUTED, labelsize=8)
        ax.set_title(f"{lab}\n{info[lab]['age']:.1f} Gyr, μ {info[lab]['mu']:.2f}, E {info[lab]['E']:.3f}, KS {info[lab]['ks']:.4f}, p {info[lab]['p']:.2f}",
                     fontsize=9, color=col if col != "#8ab8ee" else "#4d8fd6", loc="left")
        ax.set_xlabel("F606W − F814W", color=INK, fontsize=9)
        if i == 0:
            ax.set_ylabel("F606W", color=INK)
        else:
            ax.set_yticklabels([])
    cax = fig.add_axes([0.992, 0.52, 0.006, 0.3]); fig.colorbar(im, cax=cax).set_label("(model − data) / √N per cell", fontsize=8, color=INK)
    ax1 = fig.add_subplot(gs[1, :3]); ax2 = fig.add_subplot(gs[1, 3:])
    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    lb = np.arange(v0, v1 + 1e-6, 0.1); nd, _ = np.histogram(obs[:, 1], bins=lb); xc = 0.5 * (lb[1:] + lb[:-1])
    ax1.fill_between(xc, -1 / np.sqrt(np.maximum(nd, 1)), 1 / np.sqrt(np.maximum(nd, 1)), color="#e6e5e1", lw=0, label="data ±1σ (Poisson)")
    vv = np.linspace(v0, v1, 400); cd = lambda q: np.searchsorted(np.sort(q[:, 1]), vv) / len(q)
    for lab, m, col, ls in PICKS:
        q = scmd[lab]; nm, _ = np.histogram(q[:, 1], bins=lb); nm = nm * len(obs) / len(q)
        ax1.plot(xc, nm / np.maximum(nd, 1) - 1, color=col, ls=ls, lw=1.8, label=lab)
        ax2.plot(vv, cd(q) - cd(obs), color=col, ls=ls, lw=1.8)
    ax1.axhline(0, color=MUTED, lw=0.8); ax2.axhline(0, color=MUTED, lw=0.8)
    for ax in (ax1, ax2):
        ax.axvline(sgb, color=MUTED, lw=0.6, ls=":"); ax.set_xlabel("F606W", color=INK)
    ax1.set_ylim(-0.6, 0.6); ax1.set_ylabel("model / data − 1 (0.1 mag bins)", color=INK)
    ax1.set_title("luminosity function of the fit stars: model vs data (dotted: SGB)", fontsize=10, color=INK, loc="left"); ax1.legend(frameon=False, fontsize=8, ncol=3)
    ax2.set_ylabel("cumulative fraction: model − data", color=INK); ax2.set_title("cumulative F606W distribution vs data", fontsize=10, color=INK, loc="left")
    fig.suptitle(f"{cl}: the sCMDs of the five cells against the data (red = model has too many stars, blue = too few)", fontsize=12, color=INK, x=0.01, ha="left")
    fig.text(0.01, 0.005, c["note"] + ". sCMDs: 8 catalogues per cell, scaled to the data count.", fontsize=8, color=MUTED)
    fig.subplots_adjust(left=0.04, right=0.985, top=0.9, bottom=0.07)
    fig.savefig(f"{HERE}/why_old_scmd_{cl}.png", dpi=110, facecolor="white"); plt.close(fig)
    # ---------------- figure 3: sCMDs over the data
    fig, A = plt.subplots(2, 5, figsize=(22, 11), sharey="row")
    rng = np.random.default_rng(1)
    for i, (lab, m, col, ls) in enumerate(PICKS):
        q = scmd[lab]; q = q[rng.choice(len(q), min(len(q), len(obs)), replace=False)]
        for j, ax in enumerate(A[:, i]):
            ax.scatter(obs[:, 0], obs[:, 1], s=2.2 if j else 1.2, color=GREY, lw=0, label=f"data ({len(obs)} stars)")
            ax.scatter(q[:, 0], q[:, 1], s=2.2 if j else 1.2, color=col, lw=0, alpha=0.45, label=f"sCMD ({len(q)} stars shown)")
            ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=8)
            ax.set_xlabel("F606W − F814W", color=INK, fontsize=9)
        A[0, i].set_xlim(np.percentile(obs[:, 0], 0.5) - 0.03, np.percentile(obs[:, 0], 99.5) + 0.03); A[0, i].set_ylim(v1 + 0.05, v0 - 0.05)
        A[1, i].set_xlim(to_c - 0.07, to_c + 0.17); A[1, i].set_ylim(sgb + 1.3, sgb - 0.7)
        A[0, i].set_title(f"{lab}\n{info[lab]['age']:.1f} Gyr, μ {info[lab]['mu']:.2f}, E {info[lab]['E']:.3f}, KS {info[lab]['ks']:.4f}, p {info[lab]['p']:.2f}",
                          fontsize=9.5, color=col if col != "#8ab8ee" else "#4d8fd6", loc="left")
    A[0, 0].set_ylabel("F606W", color=INK); A[1, 0].set_ylabel("F606W (turnoff and subgiant zoom)", color=INK)
    A[0, 0].legend(frameon=False, fontsize=8, loc="lower left", markerscale=5)
    fig.suptitle(f"{cl}: each cell's synthetic CMD (colour) over the observed fit stars (grey); Ying 2025: {c['pub']} Gyr", fontsize=12, color=INK, x=0.01, ha="left")
    fig.text(0.01, 0.005, c["note"] + ". sCMDs from the frozen production code with each fit's setup (ASTs, binaries, ridge cut), subsampled to the data count.", fontsize=8, color=MUTED)
    fig.subplots_adjust(left=0.04, right=0.99, top=0.9, bottom=0.06, hspace=0.25, wspace=0.08)
    fig.savefig(f"{HERE}/why_old_overlay_{cl}.png", dpi=105, facecolor="white"); plt.close(fig)
    print("saved", cl, flush=True)
txt = "\n".join(out); open(f"{HERE}/why_old_cmds.txt", "w").write(txt + "\n"); print(txt)
