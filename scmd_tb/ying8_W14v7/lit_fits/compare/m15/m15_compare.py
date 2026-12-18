#!/usr/bin/env python3
"""M15: W against real isochrones for the same physics.
Part 1, isochrones (same var set and age; MIST colours on L/Teff/g for every model, so only the models differ):
  W (emul_W14/gc_v7/iso_m15w1000; [Fe/H] converted so Z = our gs98getz = the DSEP4 runs' Z),
  DSEP4 Monte Carlo real tracks + pyeep (M15/iso_dsep4mc; our getz), and
  Ying's tracks + his iso2 (Catherine/M15/outiso/feh227.<run>; Martin's getz, Z 12 % higher).
  Panels: CMD overlay of one set; MS colour, RGB colour and mass at fixed M606; SGB M606 at fixed colour; stars per
  0.1 mag; each as MODEL - DSEP4 (median over sets, 12 / 13 / 14 Gyr).
Part 2, posteriors: the three production M15 fits (identical setup: data, ridge cut, nearest AST errors, IMF -1.0,
  binaries 0.017; W and DSEP4 in MIST colours, Ying's isochrones in his published colours) on the common ground: the
  500 DSEP4 sets, mu 15.30-15.60, E 0-0.12, ages <= 15.0 (the DSEP4 grid top). Strict rule (posterior_lit flat).
    m15_compare.py -> m15_isochrones.png, m15_posteriors.png, m15_compare.txt (this folder)"""
import json, os, sys
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
L = f"{S}/ying8_W14v7/lit_fits"
sys.path.insert(0, f"{L}/hypo/code"); sys.path.insert(0, L); sys.path.insert(0, f"{S}/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block, theo_blocks                   # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
import posterior_lit as PL                                            # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED = "#1a1a1a", "#5f5e5a"
C = {"W": "#257de0", "DSEP4": "#1a1a1a", "Ying": "#f47230"}
bc = BCTable(f"{S}/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")
out = []

# ------------------------------------------------------------------------------------------------ part 1: isochrones
G_MS = np.linspace(4.4, 6.0, 50); G_RG = np.linspace(0.6, 2.8, 40); G_SG = np.linspace(0.02, 0.12, 30)
EDGES = np.arange(0.5, 6.51, 0.1)


def branches(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    tip = int(np.argmin(v)); m, v, c = m[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(m < 1.2, c, 9))); j = i + int(np.argmax(c[i:] >= c[i] + 0.05))
    return m, v, c, i, j


def feats(m, v, c):
    m, v, c, i, j = branches(m, v, c)
    vm, cm, mm = v[:i + 1], c[:i + 1], m[:i + 1]; o = np.argsort(vm)
    vg, cg = v[j:], c[j:]; og = np.argsort(vg)
    k = np.maximum.accumulate(c[i:j + 1] - c[i]); u, idx = np.unique(k, return_index=True)
    mmd = np.linspace(m[0], m[-1], 400000); h, _ = np.histogram(np.interp(mmd, m, v), bins=EDGES, weights=mmd ** -1.0)
    return dict(ms=np.interp(G_MS, vm[o], cm[o]), rg=np.interp(G_RG, vg[og], cg[og]), mass=np.interp(G_MS, vm[o], mm[o]),
                sgb=np.interp(G_SG, u, v[i:j + 1][idx]), lf=h / h.sum(), cmd=(c, v))


def models(run, age):
    out_ = {}
    a = w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m15w1000/{run}/isos/isochrones_example.txt", age)
    out_["W"] = mags(a, bc)
    t, rows = select_age(read_isochrones(f"/dartfs-hpc/scratch/f007058/M15/iso_dsep4mc/{run}/isos/isochrones_example.txt"), age, True)
    if abs(t - age * 1e9) < 1e6:
        out_["DSEP4"] = mags(rows[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy(), bc)
    b = theo_blocks(f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{run}")
    if round(age * 1000) in b:
        out_["Ying"] = mags(b[round(age * 1000)][:, :4], bc)
    return {k: tuple(np.asarray(x) for x in v) for k, v in out_.items()}


d4runs = [int(x) for x in open(f"{S}/m15_final_mc/runs.txt").read().split()]
wruns = set(int(x) for x in open(f"{S}/m15_final_W14v7_1000/runs.txt").read().split())
sets = [r for r in d4runs if r in wruns][:24]
AGES = (12.0, 13.0, 14.0)
F = {a: {k: [] for k in ("W", "Ying")} for a in AGES}
cmd_show = None
for r in sets:
    for a in AGES:
        try:
            M = models(r, a)
            f = {k: feats(*v) for k, v in M.items()}
        except Exception as ex:                                    # noqa: BLE001
            print(r, a, "skip", repr(ex)[:80]); continue
        if "DSEP4" not in f:
            continue
        for k in ("W", "Ying"):
            if k in f:
                F[a][k].append({q: f[k][q] - f["DSEP4"][q] for q in ("ms", "rg", "mass", "sgb")} | {"lf": f[k]["lf"] / np.maximum(f["DSEP4"]["lf"], 1e-12) - 1})
        if cmd_show is None and a == 13.0 and len(f) == 3:
            cmd_show = (r, {k: f[k]["cmd"] for k in f})
out.append(f"Part 1: {len(sets)} sets (in the 500 DSEP4 and the W runs), MODEL - DSEP4 (median), MIST colours on L/Teff/g")
for a in AGES:
    for k in ("W", "Ying"):
        x = F[a][k]
        if not x:
            continue
        med = {q: np.nanmedian(np.array([y[q] for y in x]), axis=0) for q in ("ms", "rg", "mass", "sgb")}
        out.append(f"  {a:4.0f} Gyr {k:4s} ({len(x)} sets): MS colour {np.nanmedian(med['ms']):+.4f}, RGB colour {np.nanmedian(med['rg']):+.4f}, "
                   f"SGB M606 {np.nanmedian(med['sgb']):+.4f}, mass at fixed M606 {np.nanmedian(med['mass']):+.5f} "
                   f"(range {np.nanmin(med['mass']):+.4f} .. {np.nanmax(med['mass']):+.4f})")

fig, axs = plt.subplots(2, 3, figsize=(17, 9.5))
for ax in axs.flat:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
r, cm = cmd_show
ax = axs[0, 0]
for k in ("DSEP4", "W", "Ying"):
    c, v = cm[k]
    ax.plot(c, v, color=C[k], lw=1.6 if k != "DSEP4" else 2.2, ls="-" if k != "Ying" else "--",
            label={"DSEP4": "DSEP4 real tracks (our code)", "W": "W emulator", "Ying": "Ying's tracks + his iso code"}[k])
ax.set_xlim(0.40, 0.95); ax.set_ylim(6.2, 0.5); ax.set_xlabel("F606W − F814W (MIST)", color=INK); ax.set_ylabel("M606", color=INK)
ax.set_title(f"Set {r}, 13 Gyr", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=8, loc="lower left")
shade = {12.0: 0.45, 13.0: 0.7, 14.0: 1.0}
for ax, q, x, xl, yl, ttl in ((axs[0, 1], "ms", G_MS, "M606 (main sequence)", "Δ colour vs DSEP4", "MS colour at fixed magnitude"),
                              (axs[0, 2], "rg", G_RG, "M606 (giant branch)", "Δ colour vs DSEP4", "RGB colour at fixed magnitude"),
                              (axs[1, 0], "sgb", G_SG, "colour − turnoff colour", "Δ M606 vs DSEP4", "SGB magnitude at fixed colour"),
                              (axs[1, 1], "mass", G_MS, "M606 (main sequence)", "Δ mass vs DSEP4 (Msun)", "mass at fixed magnitude"),
                              (axs[1, 2], "lf", 0.5 * (EDGES[1:] + EDGES[:-1]), "M606", "MODEL / DSEP4 − 1", "stars per 0.1 mag (IMF −1.0)")):
    for a in AGES:
        for k in ("W", "Ying"):
            y = np.array([z[q] for z in F[a][k]])
            if not len(y):
                continue
            med = np.nanmedian(y, axis=0)
            ax.plot(x, med, color=C[k], lw=1.8, alpha=shade[a], ls="-" if k == "W" else "--", label=f"{k} {a:.0f} Gyr")
    ax.axhline(0, color=MUTED, lw=0.8); ax.set_xlabel(xl, color=INK); ax.set_ylabel(yl, color=INK)
    ax.set_title(ttl, fontsize=10, color=INK, loc="left")
    if q == "sgb":
        ax.invert_yaxis()
    if q == "lf":
        ax.set_ylim(-0.5, 0.5)
axs[0, 1].legend(frameon=False, fontsize=7, ncol=2)
fig.suptitle(f"M15, same physics set and age, MIST colours on L/Teff/g: W (solid) and Ying's isochrones (dashed) minus our real DSEP4 tracks "
             f"(median of {len(sets)} sets; light→dark = 12, 13, 14 Gyr)", fontsize=11, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.05, right=0.99, top=0.91, bottom=0.07, hspace=0.32, wspace=0.27)
fig.savefig(f"{HERE}/m15_isochrones.png", dpi=125, facecolor="white")

# ------------------------------------------------------------------------------------------------ part 2: posteriors
FITS = {"W (MIST)": (f"{S}/m15_final_W14v7_1000_refined", f"{S}/m15_final_W14v7_1000/m15_age_limits.json", C["W"]),
        "DSEP4 real tracks (MIST)": (f"{S}/m15_final_mc_refined", f"{S}/m15_final_mc/m15_age_limits_d4mc.json", C["DSEP4"]),
        "Ying's isochrones (his colours)": (f"{S}/m15_final_yingiso_refined", None, C["Ying"])}
BOX = ((15.30, 15.60), (0.0, 0.12)); AMAX = 15.0
common = set(d4runs)
res = {}
out.append(f"\nPart 2: posteriors on the common ground: {len(common)} DSEP4 sets, mu {BOX[0]}, E {BOX[1]}, ages <= {AMAX}")
for lab, (G, limf, col) in FITS.items():
    raw = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
    if limf:
        lim = {int(k): v for k, v in json.load(open(limf)).items()}
        raw = raw[raw.age_gyr < raw.simulation_id.map(lim).fillna(99) - 1e-6]
    r_ = raw[raw.simulation_id.isin(common) & raw.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6)
             & raw.extinction_ebv.between(BOX[1][0] - 1e-6, BOX[1][1] + 1e-6) & (raw.age_gyr <= AMAX + 1e-6)]
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = boot.mean(), boot.std()
    w = PL.variant(r_, PL.Kernel(boot), m0, s0, None, mode="flat"); p = w.P_KS_normalized.values
    w = w.assign(mu0=w.distance_modulus - PL.R * w.extinction_ebv)
    b = r_.sort_values("ks_statistic").drop_duplicates(["simulation_id", "age_gyr"]).assign(z=lambda x: (x.ks_statistic - m0) / s0)
    prof = b.groupby("age_gyr").agg(zbest=("z", "min"), npass=("z", lambda z: int((z <= 3).sum())))
    res[lab] = (w, prof, col)
    a = np.sum(p * w.age_gyr); sd = np.sqrt(np.sum(p * (w.age_gyr - a) ** 2))
    out.append(f"  {lab:32s}: age {a:.2f} +- {sd:.2f}, mu0 {np.sum(p * w.mu0):.3f}, E {np.sum(p * w.extinction_ebv):.4f}, "
               f"{w.simulation_id.nunique()} sets carry weight; best z per age " +
               " ".join(f"{k:.0f}:{v:+.1f}" for k, v in prof.zbest.items() if abs(k - round(k)) < 1e-6))
fig, axs = plt.subplots(1, 4, figsize=(18, 4.6))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
for lab, (w, prof, col) in res.items():
    for ax, q, bins in ((axs[0], "age_gyr", np.arange(9.95, 15.16, 0.2)), (axs[1], "mu0", np.arange(15.00, 15.45, 0.0125)),
                        (axs[2], "extinction_ebv", np.arange(-0.0025, 0.1226, 0.005))):
        y, e = np.histogram(w[q], bins=bins, weights=w.P_KS_normalized); ax.stairs(y / y.sum(), e, color=col, lw=2, label=lab)
    axs[3].plot(prof.index, prof.zbest, color=col, lw=2)
axs[0].axvspan(13.39 - 0.39, 13.39 + 0.39, color="#d9d8d4", lw=0, zorder=0)
for ax, xl in zip(axs, ("Age (Gyr)", "μ0 = μ − 2.68 E", "E(F606W − F814W)", "Age (Gyr)")):
    ax.set_xlabel(xl, color=INK)
for ax in axs[:3]:
    ax.set_yticks([])
axs[3].axhline(3, color=MUTED, lw=0.8, ls="--"); axs[3].set_ylim(0, 10); axs[3].set_ylabel("best z per age", color=INK)
axs[0].set_title("age (band: Ying 2025, 13.39 ± 0.39)", fontsize=10, color=INK, loc="left")
axs[0].legend(frameon=False, fontsize=8, loc="upper left")
fig.suptitle("M15, identical pipeline, same 500 physics sets, μ 15.30–15.60, E 0–0.12, ages ≤ 15: only the isochrones differ",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.03, right=0.99, top=0.85, bottom=0.14, wspace=0.22)
fig.savefig(f"{HERE}/m15_posteriors.png", dpi=125, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/m15_compare.txt", "w").write(txt + "\n"); print(txt)
