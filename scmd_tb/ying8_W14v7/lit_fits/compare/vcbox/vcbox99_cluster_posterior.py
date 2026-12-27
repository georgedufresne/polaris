"""<CL>_VCBOX99 posterior against Martin Ying's own 2D-KS posterior and his Table 7 row, both weighting rules on one figure.

2026-12-27. Same layout as ngc5053_vcbox99_posterior.py, for NGC 4147, M55 (M55A) and M15. Usage:
    python vcbox99_cluster_posterior.py NGC4147 M55A M15
Per cluster, four things on one set of axes (age, distance modulus, reddening, [Fe/H]):
- <CL>_VCBOX99 strict posterior (blue bars): our W ext + age head v8 isochrones in his recipe (his Z, the cluster's V&C
  colour table, binary fraction and PDMF from the papers he cites, his box, his ages 8-16, 1000 sets, 2D KS at the 99th
  percentile). Weight = bootstrap-null density, cut at null mean + 3 sd (our rule).
- The same fit with his weighting rule (dark blue step): Gaussian in KS - KS_min. His width is s = 0.003 in his KS units;
  our KS values differ from his, so the same relative width (0.003 / his best KS) x our best KS is used. M15: his on-disk
  file is not his published fit, so the mean factor of the four clusters whose files reproduce his rows (0.25) is used.
- His own 2D-KS results (aqua step), chi2 < 1, Gaussian s = 0.003 (audit C20). [Fe/H] per set from his Zenodo var table.
  NGC 4147: NGC4147/utile/NGC4147_chi2_vorbin.csv (the 2D-KS run despite its name), M55: M55/utile/M55_2dks_chi2.csv.
  M15: his half-finished on-disk rerun (outchi2_2dks_rerun, collected in audit/A8_work); 73% of its cells sit at the box
  corner and it does not give his published row (audit C16), so it is drawn dotted; no [Fe/H] (no Zenodo table for M15).
- Ying 2025 Table 7 "2D K-S" row (dashed), drawn as a Gaussian from mean +- sd.
Output: <cl>_vcbox99_posterior.png and .txt here.
"""
import os, sys
import h5py
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FITS = os.path.join(os.path.dirname(os.path.dirname(HERE)), "fits")
CAT = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
ZEN = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo"
AUD = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_work"
INK, MUTED, RULE = "#1a1a1a", "#5f5e5a", "#d9d8d4"
BLUE, BLUE_DK, AQUA = "#257de0", "#0f4a96", "#00b894"
AQUA_TXT = MUTED                                   # text stays in text ink
HIS_S = 0.003
REL_MEAN = 0.25          # mean 0.003 / best over M30 0.263, M55 0.223, NGC 4147 0.301, NGC 5053 0.202

CFG = {
    "NGC4147": dict(fit="NGC4147_VCBOX99", title="NGC 4147", his=f"{CAT}/NGC4147/utile/NGC4147_chi2_vorbin.csv",
                    h5=f"{ZEN}/NGC4147/NGC4147_MC_iso.h5", his_ok=True,
                    ying={"age": (12.48, 0.54), "dm": (16.48, 0.03), "ebv": (0.01, 0.01), "feh": (-1.74, 0.10)},
                    box={"dm": (16.20, 16.50), "ebv": (0.0, 0.03)},
                    edges={"dm": np.arange(16.195, 16.5151, 0.01), "ebv": np.arange(-0.001, 0.0331, 0.002),
                           "feh": np.arange(-2.20, -1.299, 0.04)},
                    xlim={"dm": (16.16, 16.56), "ebv": (-0.002, 0.042), "feh": (-2.20, -1.30)}),
    "M55A": dict(fit="M55A_VCBOX99", title="M55", his=f"{CAT}/M55/utile/M55_2dks_chi2.csv",
                 h5=f"{ZEN}/M55/M55_MC_iso.h5", his_ok=True,
                 ying={"age": (12.22, 0.56), "dm": (14.03, 0.05), "ebv": (0.10, 0.01), "feh": (-1.77, 0.09)},
                 box={"dm": (13.80, 14.10), "ebv": (0.08, 0.15)},
                 edges={"dm": np.arange(13.795, 14.1151, 0.01), "ebv": np.arange(0.079, 0.1531, 0.002),
                        "feh": np.arange(-2.30, -1.299, 0.04)},
                 xlim={"dm": (13.76, 14.16), "ebv": (0.075, 0.165), "feh": (-2.30, -1.30)}),
    "M15": dict(fit="M15_VCBOX99", title="M15", his=f"{AUD}/m15_outchi2_2dks_rerun_all.csv", h5=None, his_ok=False,
                ying={"age": (13.39, 0.39), "dm": (15.49, 0.03), "ebv": (0.08, 0.01), "feh": (-2.30, 0.07)},
                box={"dm": (15.30, 15.60), "ebv": (0.08, 0.15)},
                edges={"dm": np.arange(15.295, 15.6151, 0.01), "ebv": np.arange(0.079, 0.1531, 0.002),
                       "feh": np.arange(-2.70, -1.799, 0.04)},
                xlim={"dm": (15.26, 15.66), "ebv": (0.075, 0.165), "feh": (-2.70, -1.80)},
                spike_txt={"dm": (15.585, 0.97, "right"), "ebv": (0.104, 0.60, "left")}),
}
FMT = {"age": ".2f", "dm": ".2f", "ebv": ".3f", "feh": ".2f"}
AGE_EDGES, AGE_XLIM = np.arange(7.9, 16.11, 0.2), (9.6, 16.6)


def stats(f, wt, par):
    x = f[par].to_numpy(dtype=float)
    ok = np.isfinite(x)
    if not ok.any():
        return np.nan, np.nan
    q = wt[ok] / wt[ok].sum()
    m = (q * x[ok]).sum()
    return m, np.sqrt((q * (x[ok] - m) ** 2).sum())


def his_frame(c):
    d = pd.read_csv(c["his"])
    d = d[d.chi2 < 1].copy()
    feh = {}
    if c["h5"]:
        with h5py.File(c["h5"], "r") as h:
            k0 = next(iter(h.keys()))
            i = [x.decode() for x in h[f"{k0}/var/block0_items"][()]].index("FeH")
            feh = {r: h[f"{r}/var/block0_values"][0, i] for r in d.mc_num.unique() if f"{r}" in h}
    return d, pd.DataFrame({"age": d.age / 1000, "dm": d.dm, "ebv": d.red, "feh": d.mc_num.map(feh) if feh else np.nan,
                            "ks": d.chi2})


def edge_weights(f, wt, c):
    q = wt / wt.sum()
    (dlo, dhi), (elo, ehi) = c["box"]["dm"], c["box"]["ebv"]
    return (f"top Gyr (>= 15.0) {q[f.age.to_numpy() >= 14.999].sum():.2f}, mu at {dlo:.2f} {q[f.dm.to_numpy() <= dlo + 0.005].sum():.2f}"
            f" / {dhi:.2f} {q[f.dm.to_numpy() >= dhi - 0.005].sum():.2f}, E at {elo:.2f} {q[f.ebv.to_numpy() <= elo + 0.0015].sum():.2f}"
            f" / {ehi:.2f} {q[f.ebv.to_numpy() >= ehi - 0.0015].sum():.2f}")


def plot(cl):
    c = CFG[cl]
    fit = f"{FITS}/{c['fit']}_refined"
    w = pd.read_csv(f"{fit}/posterior_strict/posterior_weights.csv")
    ours = pd.DataFrame({"age": w.age_gyr, "dm": w.distance_modulus, "ebv": w.extinction_ebv, "feh": w.FeH,
                         "ks": w.ks_statistic})
    d, his = his_frame(c)
    his_best = his.ks.min()
    rel = HIS_S / his_best if c["his_ok"] else REL_MEAN
    s_ours = rel * ours.ks.min()
    rel_txt = (f"width {rel:.2f} $\\times$ best KS, as his" if c["his_ok"] else
               f"width {rel:.2f} $\\times$ best KS, his mean factor over the clusters his files reproduce")
    his_lab = (f"His own 2D-KS results file ({his.ks.size:,} cells, {d.mc_num.nunique():,} sets), his weighting rule"
               if c["his_ok"] else
               f"His on-disk M15 2D-KS rerun ({his.ks.size:,} cells, {d.mc_num.nunique():,} sets; half finished, 73% of "
               f"cells at the box corner): NOT the fit behind his 13.39")
    series = [
        ("ours", ours, w.P_KS_normalized.to_numpy(), BLUE, "bars",
         f"Ours: W8 isochrones in his recipe and box, KS 99th, our weighting (bootstrap noise): "
         f"{w.simulation_id.nunique()} of 1000 sets pass"),
        ("ours_his", ours, np.exp(-0.5 * ((ours.ks - ours.ks.min()) / s_ours) ** 2).to_numpy(), BLUE_DK, "step",
         f"Ours, same fit, his weighting rule (Gaussian in KS $-$ KS$_{{min}}$, {rel_txt})"),
        ("his", his, np.exp(-0.5 * ((his.ks - his_best) / HIS_S) ** 2).to_numpy(), AQUA,
         "step" if c["his_ok"] else "dots", his_lab),
    ]
    edges = dict(c["edges"], age=AGE_EDGES)
    xlims = dict(c["xlim"], age=AGE_XLIM)
    panels = [("age", "Age (Gyr)"), ("dm", r"Distance modulus $\mu_{606}$"), ("ebv", "E(F606W$-$F814W)"), ("feh", "[Fe/H]")]
    lines = [f"{c['fit']}: our best KS {ours.ks.min():.5f}, his-rule width on ours {s_ours:.5f} ({rel:.3f} x best); "
             f"his file best {his_best:.5f}, s {HIS_S}"]
    fig, axes = plt.subplots(1, 4, figsize=(17, 5.0), gridspec_kw=dict(width_ratios=[1.45, 1, 1, 1]))
    H = {}
    for ax, (par, xlabel) in zip(axes, panels):
        xlim = xlims[par]
        top, arts, labs, spike = 0, [], [], []
        for name, f, wt, col, kind, _ in series:
            x = f[par].to_numpy(dtype=float)
            ok = np.isfinite(x)
            if not ok.any():
                continue
            p, e = np.histogram(x[ok], bins=edges[par], weights=wt[ok])
            dens = p / p.sum() / np.diff(e)
            ctr = 0.5 * (e[1:] + e[:-1])
            if kind == "bars":
                art = ax.bar(ctr, dens, width=np.diff(e) * 0.82, color=col, alpha=0.9, linewidth=0, zorder=2)
            elif kind == "step":
                art = ax.stairs(dens, e, color=col, linewidth=2, zorder=3)
            else:                                  # M15 rerun: corner spike capped just above our curves, labelled
                dd = np.minimum(dens, top * 1.12) if par in ("dm", "ebv") else dens
                art = ax.stairs(dd, e, color=col, linewidth=2, linestyle=(0, (1, 1.6)), zorder=3)
            m, sd = stats(f, wt, par)
            H.setdefault(name, art); arts.append(art); labs.append(f"{m:{FMT[par]}} $\\pm$ {sd:{FMT[par]}}")
            lines.append(f"{name:9s} {par:4s} {m:8.3f} +- {sd:.3f}")
            if kind == "dots" and par in ("dm", "ebv"):     # M15 rerun: capped corner spike, labelled
                spike.append((ctr[np.argmax(dens)], p.max() / p.sum()))
                continue
            top = max(top, dens.max())
        m, sd = c["ying"][par]
        xx = np.linspace(*xlim, 600)
        g = np.exp(-0.5 * ((xx - m) / sd) ** 2) / (sd * np.sqrt(2 * np.pi))
        art, = ax.plot(xx, g, color=INK, linewidth=1.4, linestyle=(0, (5, 2.5)), zorder=4)
        H.setdefault("ying", art); arts.append(art); labs.append(f"{m:g} $\\pm$ {sd:g}")
        top = max(top, g.max())
        if par == "age":
            ax.axvspan(16.0, xlim[1], color=RULE, alpha=0.5, linewidth=0, zorder=0)
            ax.text(16.06, top * 0.98, "beyond his\nisochrones", color=MUTED, fontsize=8.5, va="top")
        elif par in c["box"]:
            lo, hi = c["box"][par]
            for xb in (lo, hi):
                if xlim[0] < xb < xlim[1]:
                    ax.axvline(xb, ymax=0.70, color=MUTED, linewidth=1, linestyle=(0, (2, 3)), zorder=1)
            ax.text(hi + (xlim[1] - xlim[0]) * 0.03, 0.70, "his box\nedge", color=MUTED, fontsize=8.5, va="top",
                    transform=ax.get_xaxis_transform())
        for xs, fr in spike:                       # placed in the empty part of each panel (M15 only)
            tx, ty, ha = c["spike_txt"][par]
            ax.text(tx, ty, f"his rerun: {fr:.0%} of its\nweight at {xs:{FMT[par]}} (capped)", ha=ha, va="top",
                    fontsize=8.5, color=AQUA_TXT, transform=ax.get_xaxis_transform())
        ax.legend(arts, labs, loc="upper left", frameon=False, fontsize=8.5, labelcolor=INK, handlelength=1.6,
                  bbox_to_anchor=(0.0, 1.0), borderaxespad=0)
        ax.set_xlim(*xlim); ax.set_ylim(0, top * 1.55); ax.set_yticks([])
        ax.set_xlabel(xlabel, color=INK)
        ax.tick_params(colors=MUTED, labelcolor=INK)
        ax.spines[["top", "right", "left"]].set_visible(False); ax.spines["bottom"].set_color(MUTED)
    axes[0].set_ylabel("posterior density", color=INK)
    fig.legend([H[n] for n, *_ in series] + [H["ying"]], [s[-1] for s in series] +
               [f"Ying 2025 Table 7 \"2D K-S\" row, drawn as a Gaussian from his mean $\\pm$ sd"
                + ("" if c["his_ok"] else " (not reproducible from his files; a replica of his code gives 13.2)")],
               loc="upper left", ncol=1, frameon=False, fontsize=9.5, bbox_to_anchor=(0.005, 0.95), labelcolor=INK)
    a0, a1, a2 = (stats(f, wt, "age") for _, f, wt, *_ in series)
    ya = c["ying"]["age"]
    tail = (f"his own 2D-KS results {a2[0]:.2f} $\\pm$ {a2[1]:.2f}, Table 7 {ya[0]:.2f} $\\pm$ {ya[1]:.2f}" if c["his_ok"]
            else f"Table 7 {ya[0]:.2f} $\\pm$ {ya[1]:.2f} (his on-disk rerun {a2[0]:.2f} $\\pm$ {a2[1]:.2f})")
    fig.suptitle(f"{c['title']} age: ours {a0[0]:.2f} $\\pm$ {a0[1]:.2f} Gyr ({a1[0]:.2f} $\\pm$ {a1[1]:.2f} with his weighting), "
                 + tail, x=0.01, ha="left", y=0.995, fontsize=12, color=INK)
    fig.text(0.01, 0.015, "Each curve: lowest-KS cell per (set, age), flat over sets. Our weighting: bootstrap-null density, "
             "cut at null mean + 3 sd. His weighting: Gaussian in KS above the best fit, width set relative to the best fit. "
             "Dotted lines: his box.", fontsize=8.5, color=MUTED)
    fig.subplots_adjust(left=0.025, right=0.99, top=0.70, bottom=0.16, wspace=0.07)
    out = os.path.join(HERE, f"{cl.lower()}_vcbox99_posterior.png")
    fig.savefig(out, dpi=130, facecolor="white"); plt.close(fig)
    for name, f, wt, *_ in series:
        lines.append(f"{name:9s} edges: {edge_weights(f, wt, c)}; n_eff sets "
                     f"{1 / (((pd.Series(wt / wt.sum()).groupby((w.simulation_id if name != 'his' else d.mc_num).to_numpy()).sum()) ** 2).sum()):.0f}")
    txt = os.path.join(HERE, f"{cl.lower()}_vcbox99_posterior.txt")
    open(txt, "w").write("\n".join(lines) + "\n")
    print(out); print(open(txt).read())


if __name__ == "__main__":
    for cl in sys.argv[1:] or ["NGC4147", "M55A", "M15"]:
        plot(cl)
