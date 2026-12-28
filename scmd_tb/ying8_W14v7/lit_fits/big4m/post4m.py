#!/usr/bin/env python3
"""M30 posterior with ~4M-star sCMDs (Martin's sample size) against the n_obs fit, his own file and his Table 7.

    post4m.py      -> m30_4m_posterior.txt / .png here, M30_VCBOX99_4M/post4m_summary.json

Inputs: M30_VCBOX99_4M/units/*.csv (fit4m.py), bootstrap_4m.csv (boot4m.py); the n_obs fit M30_VCBOX99 (centres.csv =
its best cell per (set, age); its bootstrap); his M30/utile/M30_chi2_2dks.csv (chi2 < 1); Zenodo M30 [Fe/H] per set.
Rules (both keep the 3-sigma cut, as asked on 12-27):
  strict = ours: KS <= null mean + 3 sd (ddof 0), weight = Scott KDE of the null at the KS (posterior_lit / posterior.py);
  his    = Gaussian in KS - KS_min, s = 0.003 (his width, audit C20), cells above our cut dropped.
Check first: the strict rule here on the n_obs centres + n_obs null must give the n_obs fit's published strict posterior.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

HERE = os.path.dirname(os.path.abspath(__file__))
L = os.path.dirname(HERE)
OUT = os.path.join(HERE, "M30_VCBOX99_4M")
FIT = os.path.join(L, "fits", "M30_VCBOX99_refined")
sys.path.insert(0, os.path.join(L, "compare", "vcbox"))
import vcbox99_cluster_posterior as V  # noqa: E402  (stats, his_frame, palette)
import matplotlib.pyplot as plt         # noqa: E402

CAT = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
H5 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/M30/M30_MC_iso.h5"
YING = {"age": (12.57, 0.54), "dm": (14.81, 0.06), "ebv": (0.03, 0.01), "feh": (-2.20, 0.10)}   # Table 7, 2D K-S
BOX = {"dm": (14.60, 14.90), "ebv": (0.0, 0.10)}
HIS_S = 0.003
LINES = []


def say(s=""):
    LINES.append(s)
    print(s)


def feh_of_runs(runs):
    import h5py
    with h5py.File(H5, "r") as h:
        k0 = next(iter(h.keys()))
        i = [x.decode() for x in h[f"{k0}/var/block0_items"][()]].index("FeH")
        return {r: float(h[f"{r}/var/block0_values"][0, i]) for r in runs if f"{r}" in h}


def null(ks):
    ks = np.asarray(ks, float)
    return ks.mean(), ks.std(), gaussian_kde(ks, bw_method="scott")


def strict(f, ks_col, boot):
    m, s, kde = null(boot)
    p = f[f[ks_col] <= m + 3 * s].copy()
    p["w"] = kde(p[ks_col].to_numpy())
    p["w"] /= p.w.sum()
    return p


def hisrule(f, ks_col, boot, s_his=HIS_S):
    m, s, _ = null(boot)
    p = f[f[ks_col] <= m + 3 * s].copy()
    k0 = f[ks_col].min()
    p["w"] = np.exp(-0.5 * ((p[ks_col] - k0) / s_his) ** 2)
    p["w"] /= p.w.sum()
    return p


def describe(name, p, runcol="run"):
    if len(p) == 0:                                      # nothing under the cut: say so, do not crash
        say(f"  {name:<44s} no (set, age) passes the cut")
        nan = float("nan")
        return dict(mean=nan, sd=nan, median=nan, p16=nan, p84=nan, sets=0, n_eff=0.0, mu=nan, mu_sd=nan,
                    ebv=nan, ebv_sd=nan, feh=nan, feh_sd=nan)
    w = p.w.to_numpy()
    ma, sa = V.stats(p, w, "age")
    md, sd = V.stats(p, w, "dm")
    me, se = V.stats(p, w, "ebv")
    mf, sf = V.stats(p, w, "feh")
    o = np.argsort(p.age.to_numpy())
    cw = np.cumsum(w[o])
    a = p.age.to_numpy()[o]
    q16, q50, q84 = (a[np.searchsorted(cw, q)] for q in (0.16, 0.5, 0.84))
    sets = p[runcol].nunique()
    neff = 1 / (p.groupby(runcol).w.sum() ** 2).sum()
    c = np.cov(p.age, p.dm, aweights=w)
    r = c[0, 1] / np.sqrt(c[0, 0] * c[1, 1])
    edge = (f"mu {BOX['dm'][0]:.2f} {w[p.dm.to_numpy() <= BOX['dm'][0] + 0.005].sum():.2f} / {BOX['dm'][1]:.2f} "
            f"{w[p.dm.to_numpy() >= BOX['dm'][1] - 0.005].sum():.2f}; E 0 {w[p.ebv.to_numpy() <= 0.0015].sum():.2f}")
    say(f"  {name:<44s} {ma:6.2f} +- {sa:4.2f}  median {q50:5.2f} [{q16:5.2f}-{q84:5.2f}]  w>=13.5 {w[p.age.to_numpy() >= 13.499].sum():4.2f}"
        f"  sets {sets:4d} (n_eff {neff:5.1f})  mu {md:6.3f}+-{sd:5.3f}  E {me:6.4f}+-{se:6.4f}  [Fe/H] {mf:5.2f}+-{sf:4.2f}"
        f"  corr(age,mu) {r:+.2f}  edges {edge}")
    return dict(mean=ma, sd=sa, median=q50, p16=q16, p84=q84, sets=int(sets), n_eff=float(neff), mu=md, mu_sd=sd,
                ebv=me, ebv_sd=se, feh=mf, feh_sd=sf)


def main():
    u = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(OUT, "units", "*.csv")))], ignore_index=True)
    c = pd.read_csv(os.path.join(OUT, "centres.csv"))
    boot4 = pd.read_csv(os.path.join(OUT, "bootstrap_4m.csv")).ks_statistic.to_numpy()
    boot1 = pd.read_csv(os.path.join(FIT, "bootstrap_2d_ks_results.csv")).ks_statistic.to_numpy()
    feh = feh_of_runs(sorted(set(u.run) | set(c.run)))
    m1, s1, _ = null(boot1)
    m4, s4, _ = null(boot4)
    say("M30_VCBOX99 rescored with ~4M-star synthetic CMDs (Martin's sample size); everything else as M30_VCBOX99")
    say(f"units {len(u)} ((set, age); centres {len(c)}), sets {u.run.nunique()}; failed {int((u.sec < 0).sum())}; "
        f"draws per unit: 1 {np.mean(u.draws == 1):.2f}, 2 {np.mean(u.draws == 2):.2f}, >=3 {np.mean(u.draws >= 3):.2f}; "
        f"CPU {u.sec[u.sec > 0].sum() / 3600:.0f} h")
    say("")
    say("Null (bootstrap at the fit's best cell; data side n_obs stars in both):")
    say(f"  n_obs model (as before): mean {m1:.5f} sd {s1:.5f} cut {m1 + 3 * s1:.5f}  ({len(boot1)} realisations)")
    say(f"  4M model              : mean {m4:.5f} sd {s4:.5f} cut {m4 + 3 * s4:.5f}  ({len(boot4)} realisations)")
    say("")
    # the strict rule here on the n_obs fit's own rows = its published posterior
    c1 = c.rename(columns={"age": "age", "mu0": "dm", "e0": "ebv"}).assign(feh=lambda d: d.run.map(feh))
    chk = describe("check: n_obs fit, strict rule re-done here", strict(c1, "ks_nobs", boot1))
    pub = pd.read_csv(os.path.join(FIT, "posterior_strict", "posterior_summary.csv"), index_col=0).loc["age"]
    say(f"  {'published n_obs strict posterior':<44s} {pub['mean']:6.2f} +- {pub['std']:4.2f}  sets {int(pub['runs'])}"
        f"   -> {'OK' if abs(chk['mean'] - pub['mean']) < 0.005 and abs(chk['sd'] - pub['std']) < 0.005 else 'MISMATCH'}")
    say("")
    ok = u[np.isfinite(u.ks4_lat)].copy()
    lat = ok.rename(columns={"mu_lat": "dm", "e_lat": "ebv"}).assign(feh=lambda d: d.run.map(feh))
    fin = ok.rename(columns={"mu_fine": "dm", "e_fine": "ebv"}).assign(feh=lambda d: d.run.map(feh))
    d, his = V.his_frame({"his": f"{CAT}/M30/utile/M30_chi2_2dks.csv", "h5": H5})
    his["run"] = d.mc_num.to_numpy()
    his["w"] = np.exp(-0.5 * ((his.ks - his.ks.min()) / HIS_S) ** 2)
    his["w"] /= his.w.sum()
    say("Best KS:  n_obs fit {:.5f} | 4M, our grid {:.5f} | 4M, fine search {:.5f} | his file {:.5f}".format(
        c.ks_nobs.min(), lat.ks4_lat.min(), fin.ks4_fine.min(), his.ks.min()))
    say(f"At each (set, age)'s n_obs best cell, the 4M KS minus the n_obs KS: median {np.median(ok.ks4_centre - ok.ks_nobs):+.5f}"
        f" (for the 200 best n_obs cells {np.median((ok.ks4_centre - ok.ks_nobs)[ok.ks_nobs.rank() <= 200]):+.5f}: their"
        f" n_obs values were lucky draws)")
    say(f"Fine search vs our grid (4M): median lattice - fine {np.median(ok.ks4_lat - ok.ks4_fine):.5f}, "
        f"> 0.001 for {np.mean(ok.ks4_lat - ok.ks4_fine > 0.001):.0%} of the (set, age)")
    for nm, f, col in (("4M, our grid", lat, "ks4_lat"), ("4M, fine", fin, "ks4_fine")):
        k = f[col].to_numpy()
        say(f"Sets with a cell within one of his widths (0.003) of the best: {nm} {f[k <= k.min() + HIS_S].run.nunique()}"
            f" of {f.run.nunique()}; his file {his[his.ks <= his.ks.min() + HIS_S].run.nunique()} of {his.run.nunique()}")
    say("")
    say("KS profile: best over sets per age, in null sd above the null mean (n_obs: n_obs null; 4M: 4M null)")
    prof = []
    for a in sorted(ok.age.unique()):
        if abs(a - round(a)) > 1e-6:                     # whole Gyr only
            continue
        b1 = c[(c.age - a).abs() < 1e-6].ks_nobs.min()
        b4 = lat[(lat.age - a).abs() < 1e-6].ks4_lat.min()
        bf = fin[(fin.age - a).abs() < 1e-6].ks4_fine.min()
        bh = his[(his.age - a).abs() < 1e-6].ks.min()
        prof.append(f"  {a:4.1f} Gyr: n_obs {(b1 - m1) / s1:+5.1f}  4M grid {(b4 - m4) / s4:+5.1f}  4M fine {(bf - m4) / s4:+5.1f}"
                    f"   (his file, in his widths above his best: {(bh - his.ks.min()) / HIS_S:4.1f})")
    for p_ in prof:
        say(p_)
    say("")
    say("Posteriors (age Gyr; all with the 3-sigma cut of their own null):")
    res = {}
    res["nobs_strict"] = describe("n_obs fit, our rule (published)", strict(c1, "ks_nobs", boot1))
    res["nobs_his"] = describe("n_obs fit, his rule (s 0.003), cut", hisrule(c1, "ks_nobs", boot1))
    P = {}
    P["lat"] = strict(lat, "ks4_lat", boot4)
    res["4m_lat_strict"] = describe("4M, our grid, our rule", P["lat"])
    P["fin"] = strict(fin, "ks4_fine", boot4)
    res["4m_fine_strict"] = describe("4M, fine search, our rule", P["fin"])
    res["4m_lat_his"] = describe("4M, our grid, his rule (s 0.003), cut", hisrule(lat, "ks4_lat", boot4))
    res["4m_fine_his"] = describe("4M, fine search, his rule (s 0.003), cut", hisrule(fin, "ks4_fine", boot4))
    # the 4M null is quieter than the n_obs one (no model noise), so its cut can fall below every fit: show where the
    # best 4M fits sit in it, and the 4M fits with the n_obs null's cut and weights for reference
    for nm, f, col in (("4M, our grid", lat, "ks4_lat"), ("4M, fine search", fin, "ks4_fine")):
        k = f[col].min()
        say(f"  ({nm}: best KS {k:.5f} = {(k - m4) / s4:+.1f} sd of the 4M null (cut {m4 + 3 * s4:.5f}), "
            f"{(k - m1) / s1:+.1f} sd of the n_obs null)")
    P["lat_n1"] = strict(lat, "ks4_lat", boot1)
    res["4m_lat_strict_nobsnull"] = describe("4M, our grid, our rule, n_obs null's cut", P["lat_n1"])
    P["fin_n1"] = strict(fin, "ks4_fine", boot1)
    res["4m_fine_strict_nobsnull"] = describe("4M, fine search, our rule, n_obs null's cut", P["fin_n1"])
    res["his_file"] = describe("his own file, his rule (no cut)", his)
    say(f"  {'his Table 7 (2D K-S)':<44s} {YING['age'][0]:6.2f} +- {YING['age'][1]:4.2f}")
    json.dump({"null_nobs": [m1, s1], "null_4m": [m4, s4], **res}, open(os.path.join(OUT, "post4m_summary.json"), "w"),
              indent=1, default=float)
    open(os.path.join(HERE, "m30_4m_posterior.txt"), "w").write("\n".join(LINES) + "\n")
    plot(c1, strict(c1, "ks_nobs", boot1), P, his, res)


def plot(c1, p1, P, his, res):
    panels = [("age", "Age (Gyr)", np.arange(7.9, 16.11, 0.2), (9.6, 16.6)),
              ("dm", r"Distance modulus $\mu_{606}$", np.arange(14.595, 14.9051, 0.01), (14.56, 14.94)),
              ("ebv", "E(F606W$-$F814W)", np.arange(-0.001, 0.1011, 0.004), (-0.004, 0.104)),
              ("feh", "[Fe/H]", np.arange(-2.70, -1.699, 0.04), (-2.70, -1.70))]
    series = [
        (p1, V.RULE, "bars", "-", f"Ours as before: synthetic CMD with n_obs (8,441) stars  "
                                    f"{res['nobs_strict']['mean']:.2f} $\\pm$ {res['nobs_strict']['sd']:.2f}"),
    ]
    for key, rk, col, ls, name in (("lat", "lat", V.BLUE, "-", "Ours with 4M synthetic stars, our (μ, E) grid"),
                                   ("fin", "fine", V.BLUE_DK, "--", "Ours with 4M stars, fine (μ, E) search like his optimiser")):
        r, f = res[f"4m_{rk}_strict"], P[key]
        if len(f) == 0:                                  # none pass the 4M null's cut: plot the n_obs-null-cut rows
            r, f, name = res[f"4m_{rk}_strict_nobsnull"], P[f"{key}_n1"], name + " (n_obs null's cut; none pass 4M's)"
        series.append((f, col, "step", ls, f"{name}  {r['mean']:.2f} $\\pm$ {r['sd']:.2f}"))
    series += [
        (his, V.AQUA, "step", "-", f"His own 2D-KS file, his weighting  {res['his_file']['mean']:.2f} $\\pm$ "
                                    f"{res['his_file']['sd']:.2f}"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.2))
    for ax, (par, lab, edges, xl) in zip(axes.ravel(), panels):
        for f, col, kind, ls, name in series:
            x = f[par].to_numpy(dtype=float)
            ok = np.isfinite(x)
            if not ok.any():
                continue
            h, _ = np.histogram(x[ok], bins=edges, weights=f.w.to_numpy()[ok])
            h = h / h.max() if h.max() > 0 else h
            if kind == "bars":
                ax.bar(edges[:-1], h, width=np.diff(edges), align="edge", color=col, edgecolor="white", lw=0.5,
                       label=name)
            else:
                ax.step(np.r_[edges[:-1], edges[-1]], np.r_[h, h[-1]], where="post", color=col, lw=2.0, ls=ls,
                        label=name)
        m, s = YING[par]
        xx = np.linspace(*xl, 400)
        ax.plot(xx, np.exp(-0.5 * ((xx - m) / s) ** 2), color=V.MUTED, lw=1.4, ls=":",
                label=f"His Table 7 (2D K-S)  {YING['age'][0]:.2f} $\\pm$ {YING['age'][1]:.2f}")
        if par in BOX:
            for b in BOX[par]:
                ax.axvline(b, color=V.MUTED, lw=0.8, ls=(0, (2, 3)))
        ax.set_xlim(*xl)
        ax.set_ylim(0, 1.12)
        ax.set_xlabel(lab, color=V.INK)
        ax.set_yticks([])
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(V.MUTED)
        ax.tick_params(colors=V.MUTED)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.01, 0.955), ncol=1, frameon=False, fontsize=9.5,
               labelcolor=V.INK)
    fig.suptitle("M30, our W8 isochrones in Martin's recipe and box (KS 99th, our 3σ cut): does a 4,000,000-star "
                 "synthetic CMD narrow the posterior?", x=0.01, ha="left", y=0.995, color=V.INK, fontsize=12)
    fig.text(0.01, 0.005, "Each curve scaled to its own peak. Dotted verticals: his box. Null for the 4M curves: "
             "n_obs fake data vs a 4M model (his null's design).", color=V.MUTED, fontsize=8.5)
    fig.tight_layout(rect=(0, 0.02, 1, 0.83))
    fig.savefig(os.path.join(HERE, "m30_4m_posterior.png"), dpi=150)


if __name__ == "__main__":
    main()
