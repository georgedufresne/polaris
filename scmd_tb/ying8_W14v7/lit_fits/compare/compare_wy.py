#!/usr/bin/env python3
"""W vs Ying's isochrones, head to head, at a cell where Ying's isochrone fits the cluster (his best cell in his box;
best_per_cluster.txt). Same physics set, same age, same colours (W through Ying's V&C + Sirianni transformation at the set's
composition, his iso2.f routines; Ying's are his published magnitudes), same (mu, E), same data and production code
(the Ying-iso fit's setup, isochrones read through the dsep path).
  row per cluster: (1) the data with both isochrones; (2) turnoff/subgiant zoom with the same masses marked;
  (3) W - Ying colour at fixed F606W (main sequence and giant branch) and F606W at fixed colour on the subgiant branch;
  (4) stars per 0.1 mag, W / Ying - 1.
KS: both at Ying's cell; W also with its own best (mu, E) at the same age (mu +-0.06 / E +-0.02 around his cell, steps
0.01 / 0.002). Note: the production W isochrones carry our Z convention (0.05 dex below his for these sets).
    compare_wy.py -> compare_wy.png, compare_wy.txt"""
import json, os, sys
import numpy as np, pandas as pd, h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
S0 = "/dartfs-hpc/scratch/f007058/scmd_tb"; E8 = f"{S0}/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, f"{S0}/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block                                # noqa: E402
from hypo_rescore import read_var                                      # noqa: E402
from isochronetoolbox.scmd import Setup, context                       # noqa: E402
from isochronetoolbox.scmd.model import read_dsep, select_age           # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
INK, MUTED, GREY, BLUE, ORANGE = "#1a1a1a", "#5f5e5a", "#b4b2a9", "#257de0", "#f47230"
CASES = {   # cluster: (Ying-iso fit dir, Ying iso template, W iso template, var template, Ying best cell (run, age, mu, E))
    "NGC4147": (f"{E8}/fits/NGC4147_yingiso_refined", f"{E8}/iso_ying/NGC4147/{{run}}/ying_cmd.{{run}}", f"{GC}/iso_ngc4147w1000/{{run}}/isos/isochrones_example.txt",
                f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", (11043, 12.0, 16.50, 0.001)),
    "M55": (f"{E8}/lit_fits/fits/M55_yingiso_refined", f"{E8}/iso_ying/M55/{{run}}/ying_cmd.{{run}}", f"{GC}/iso_m55w1000/{{run}}/isos/isochrones_example.txt",
            f"{GC}/m55_1000/var/varfeh-190.{{run}}", (20636, 12.0, 14.00, 0.085)),
    "M30": (f"{E8}/lit_fits/fits/M30_yingiso_refined", f"{E8}/iso_ying/M30/{{run}}/ying_cmd.{{run}}", f"{GC}/iso_m30w1000/{{run}}/isos/isochrones_example.txt",
            f"{GC}/m30_1000/var/varfeh-231.{{run}}", (20264, 11.8, 14.83, 0.028)),
    "M15": (f"{S0}/m15_final_yingiso_refined", "/dartfs-hpc/scratch/f007058/M15/iso_ying2025/{run}/ying_cmd.{run}", f"{GC}/iso_m15w1000/{{run}}/isos/isochrones_example.txt",
            f"{GC}/m15_1000/var/varfeh-227.{{run}}", (10213, 12.4, 15.49, 0.080)),
}
os.makedirs(f"{HERE}/compare_wy", exist_ok=True)


def vcs_bc(var):
    v = read_var(var); p = f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz"
    if not os.path.exists(p):
        import subprocess
        subprocess.run([sys.executable, f"{H}/t9/make_vcs_bc.py", f"{round(v['FeH'], 2):.2f}", f"{round(v['alphafe'], 2):.2f}", p], check=True, capture_output=True)
    return BCTable(p)


def tip_sorted(m, v, c):
    m, v, c = (np.asarray(a, float) for a in (m, v, c)); o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    t = int(np.argmin(v)); return m[:t + 1], v[:t + 1], c[:t + 1]


out = []
fig, axs = plt.subplots(len(CASES), 4, figsize=(22, 5.6 * len(CASES)), gridspec_kw=dict(width_ratios=[1.1, 1, 1, 1]))
for i, (cl, (fdir, ytpl, wtpl, vtpl, (run, age, mu, E))) in enumerate(CASES.items()):
    js = json.load(open(f"{fdir}/setup.json")); S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
    yi = read_dsep(ytpl.format(run=run)); _, yr = select_age(yi, age, True)
    Y = tip_sorted(yr.initial_mass, yr.F606W, yr.F606W - yr.F814W)
    bc = vcs_bc(vtpl.format(run=run))
    W = tip_sorted(*mags(w_block(wtpl.format(run=run), age), bc))
    # write W in the dsep format so the Ying-iso setup can score it (same data, cut, ASTs, slope, binaries)
    p = f"{HERE}/compare_wy/W_{cl}.{run}"
    with open(p, "w") as fh:
        fh.write(f"#NPTS {len(W[0])}\n#{len(W[0])} 1.0 0.0 {age * 1000:.0f}.\n# EEP Mass F606W F606W-F814W\n")
        for k, (a, b, c) in enumerate(zip(*W), 1):
            fh.write(f"{k} {a:.8f} {b:.5f} {c:.5f}\n")
    ctxY = context(S)
    SW = Setup(**{k: v for k, v in dict(js, iso=f"{HERE}/compare_wy/W_{cl}.{{run}}", iso_format="dsep").items() if k in Setup.__dataclass_fields__})
    ctxW = context(SW)
    null = pd.read_csv(f"{fdir}/bootstrap_2d_ks_results.csv").ks_statistic.values
    pv = lambda k: float(np.mean(null >= k))
    _, mkY = ctxY.model(run, age); _, mkW = ctxW.model(run, age)
    ksY = ctxY.stage3(mkY(np.random.RandomState(S.crn_seed), mu, E))["ks_statistic"]
    ksW = ctxW.stage3(mkW(np.random.RandomState(S.crn_seed), mu, E))["ks_statistic"]
    best = (9, mu, E)
    for m_ in np.round(np.arange(mu - 0.06, mu + 0.0601, 0.01), 3):
        for e_ in np.round(np.arange(max(0, E - 0.02), E + 0.0201, 0.002), 4):
            c = mkW(np.random.RandomState(S.crn_seed), float(m_), float(e_))
            k = ctxW.stage3(c)["ks_statistic"] if c is not None else 9
            if k < best[0]:
                best = (k, m_, e_)
    out.append(f"{cl}: set {run}, {age} Gyr. At Ying's cell (mu {mu}, E {E}): Ying KS {ksY:.4f} (p {pv(ksY):.2f}), W KS {ksW:.4f} (p {pv(ksW):.2f}); "
               f"W's own best cell at this age: mu {best[1]}, E {best[2]}, KS {best[0]:.4f} (p {pv(best[0]):.2f})")
    obs = ctxY.obs3
    # (1) full CMD
    ax = axs[i, 0]
    ax.scatter(obs[:, 0], obs[:, 1], s=2, color=GREY, lw=0, label=f"{cl} data")
    for (m, v, c), col, lab in ((Y, ORANGE, f"Ying (KS {ksY:.4f}, p {pv(ksY):.2f})"), (W, BLUE, f"W, same set and age (KS {ksW:.4f}, p {pv(ksW):.2f})")):
        ax.plot(c + E, v + mu, color=col, lw=1.6, label=lab)
    ax.set_ylim(obs[:, 1].max() + 0.1, obs[:, 1].min() - 0.1); ax.set_xlim(np.percentile(obs[:, 0], 0.5) - 0.05, np.percentile(obs[:, 0], 99.5) + 0.05)
    ax.set_xlabel("F606W − F814W", color=INK); ax.set_ylabel("F606W", color=INK); ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_title(f"{cl}: set {run}, {age} Gyr, μ {mu}, E {E} (Ying's best cell)", fontsize=10, color=INK, loc="left")
    # (2) turnoff / SGB zoom with equal masses
    ax = axs[i, 1]
    iy = int(np.argmin(np.where(Y[0] < 1.2, Y[2], 9))); mto, vto, cto = Y[0][iy], Y[1][iy], Y[2][iy]
    ax.scatter(obs[:, 0], obs[:, 1], s=2, color=GREY, lw=0)
    marks = list(np.linspace(mto - 0.04, mto, 5)) + list(np.linspace(mto, Y[0][min(len(Y[0]) - 1, iy + int(np.argmax(Y[2][iy:] >= cto + 0.15)))], 6)[1:])
    for (m, v, c), col in ((Y, ORANGE), (W, BLUE)):
        ax.plot(c + E, v + mu, color=col, lw=1.8)
        for M in marks:
            ax.plot(np.interp(M, m, c) + E, np.interp(M, m, v) + mu, "o", ms=5, color=col, mec="white", mew=0.5)
    for M in marks:
        ax.plot([np.interp(M, Y[0], Y[2]) + E, np.interp(M, W[0], W[2]) + E], [np.interp(M, Y[0], Y[1]) + mu, np.interp(M, W[0], W[1]) + mu], color=MUTED, lw=0.7)
    ax.set_xlim(cto + E - 0.04, cto + E + 0.20); ax.set_ylim(vto + mu + 1.2, vto + mu - 1.6)
    ax.set_xlabel("F606W − F814W", color=INK); ax.set_title("turnoff and subgiant branch; dots = same masses, joined", fontsize=10, color=INK, loc="left")
    # (3) differences in the CMD
    ax = axs[i, 2]
    def ms_rg(iso):
        m, v, c = iso; k = int(np.argmin(np.where(m < 1.2, c, 9))); j = k + int(np.argmax(c[k:] >= c[k] + 0.05))
        a = np.argsort(v[:k + 1]); b = np.argsort(v[j:]); kk = np.maximum.accumulate(c[k:j + 1] - c[k]); u, ix = np.unique(kk, return_index=True)
        return (v[:k + 1][a], c[:k + 1][a]), (v[j:][b], c[j:][b]), (u, v[k:j + 1][ix]), v[k]
    (ym, yc), (yg, ygc), (ys, ysv), yto = ms_rg(Y); (wm, wc), (wg, wgc), (ws, wsv), wto = ms_rg(W)
    gm = np.linspace(yto + 0.3, yto + 3.0, 50); gr = np.linspace(yg.min() + 0.1, yg.max(), 40); gs = np.linspace(0.02, 0.045, 10)
    ax.plot(gm - yto, np.interp(gm, wm, wc) - np.interp(gm, ym, yc), color=INK, lw=2, label="main sequence colour")
    ax.plot(gr - yto, np.interp(gr, wg, wgc) - np.interp(gr, yg, ygc), color=MUTED, lw=2, label="giant branch colour")
    ax2 = ax.twinx() if False else None
    sgb = np.interp(gs, ws, wsv) - np.interp(gs, ys, ysv)
    ax.axhline(0, color=MUTED, lw=0.8); ax.set_xlabel("F606W − turnoff F606W (Ying)", color=INK); ax.set_ylabel("W − Ying colour at fixed magnitude", color=INK)
    ax.set_title(f"W − Ying shape (SGB magnitude at fixed colour: {np.median(sgb):+.3f} mag)", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=8)
    # (4) star counts
    ax = axs[i, 3]
    edges = np.arange(-2.0, 3.01, 0.1)
    def lf(iso, vt):
        m, v, c = iso; mm = np.linspace(m[0], m[-1], 400000); h, _ = np.histogram(np.interp(mm, m, v) - vt, bins=edges, weights=mm ** S.imf_slope); return h / h.sum()
    ly, lw = lf(Y, yto), lf(W, yto)
    ok = ly > 2e-3
    ax.step(0.5 * (edges[1:] + edges[:-1])[ok], (lw / np.maximum(ly, 1e-12) - 1)[ok], where="mid", color=BLUE, lw=2)
    ax.axhline(0, color=MUTED, lw=0.8); ax.set_ylim(-0.4, 0.4)
    ax.set_xlabel("F606W − turnoff F606W (Ying)", color=INK); ax.set_ylabel("stars per 0.1 mag: W / Ying − 1", color=INK)
    ax.set_title(f"star counts (mass function slope {S.imf_slope})", fontsize=10, color=INK, loc="left")
    for a in axs[i]:
        a.spines[["top", "right"]].set_visible(False); a.spines[["left", "bottom"]].set_color(MUTED); a.tick_params(colors=MUTED, labelsize=9)
    print(out[-1], flush=True)
fig.suptitle("W vs Ying's isochrones, same physics set and age, same (Ying's) colours, at a cell where Ying's isochrone fits the cluster",
             fontsize=13, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.98, top=0.95, bottom=0.03, hspace=0.32, wspace=0.25)
fig.savefig(f"{HERE}/compare_wy.png", dpi=100, facecolor="white")
open(f"{HERE}/compare_wy.txt", "w").write("\n".join(out) + "\n")
