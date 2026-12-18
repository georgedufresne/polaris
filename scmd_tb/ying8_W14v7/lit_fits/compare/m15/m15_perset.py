#!/usr/bin/env python3
"""M15, set by set: is W's error systematic or chaotic per physics set?
  (1) per-set best cell (common ground: mu 15.30-15.60, E 0-0.12, ages <= 15) for W and real DSEP4 tracks, same 500 sets:
      best age, best z, E; scatter W vs DSEP4 and the correlation;
  (2) why the W posterior is narrow and piled up: weight concentration (top-1 / top-5 set share, effective number of sets)
      and per-age best z / passing sets;
  (3) per-set isochrone offsets W - DSEP4 at 13 and 14 Gyr (MIST on L/Teff/g, 60 sets): MS colour at M606 4.6, mass at
      M606 4.6, SGB M606 at turnoff colour + 0.03, RGB colour at M606 2.0; their spread and correlation with the inputs.
    m15_perset.py -> m15_perset.png, m15_perset.txt"""
import json, os, sys
import matplotlib
import numpy as np
import pandas as pd
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
S = "/dartfs-hpc/scratch/f007058/scmd_tb"; L = f"{S}/ying8_W14v7/lit_fits"
sys.path.insert(0, f"{L}/hypo/code"); sys.path.insert(0, L); sys.path.insert(0, f"{S}/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block                               # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
import posterior_lit as PL                                            # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); INK, MUTED = "#1a1a1a", "#5f5e5a"
BOX = ((15.30, 15.60), (0.0, 0.12)); AMAX = 15.0
d4runs = [int(x) for x in open(f"{S}/m15_final_mc/runs.txt").read().split()]
FITS = {"W": (f"{S}/m15_final_W14v7_1000_refined", f"{S}/m15_final_W14v7_1000/m15_age_limits.json"),
        "DSEP4": (f"{S}/m15_final_mc_refined", f"{S}/m15_final_mc/m15_age_limits_d4mc.json")}
mc = PL.P.read_mc_inputs("/dartfs-hpc/scratch/f007058/M15/dsep4/var/varfeh-227.{run}", d4runs).set_index("simulation_id")
out, best, post = [], {}, {}
for k, (G, limf) in FITS.items():
    raw = pd.read_csv(f"{G}/combined_2d_ks_results.csv", usecols=PL.COLS)
    lim = {int(a): b for a, b in json.load(open(limf)).items()}
    raw = raw[raw.age_gyr < raw.simulation_id.map(lim).fillna(99) - 1e-6]
    r = raw[raw.simulation_id.isin(d4runs) & raw.distance_modulus.between(BOX[0][0] - 1e-6, BOX[0][1] + 1e-6)
            & raw.extinction_ebv.between(-1e-6, BOX[1][1] + 1e-6) & (raw.age_gyr <= AMAX + 1e-6)]
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = boot.mean(), boot.std()
    b = r.sort_values("ks_statistic").drop_duplicates("simulation_id").set_index("simulation_id")
    best[k] = b.assign(z=(b.ks_statistic - m0) / s0)
    w = PL.variant(r, PL.Kernel(boot), m0, s0, None, mode="flat"); p = w.groupby("simulation_id").P_KS_normalized.sum().sort_values(ascending=False)
    post[k] = w
    out.append(f"{k}: null {m0:.4f} +- {s0:.4f}; sets passing {int((best[k].z <= 3).sum())} of {len(best[k])}; posterior: "
               f"top-1 set {p.iloc[0]:.2f}, top-5 {p.iloc[:5].sum():.2f} of the weight, effective sets {1 / np.sum(p ** 2):.1f}")
pr = best["W"].join(best["DSEP4"], lsuffix="_w", rsuffix="_d", how="inner").join(mc)
ok = (pr.z_w <= 3) & (pr.z_d <= 3)
out.append(f"per-set best age: corr(W, DSEP4) {np.corrcoef(pr.age_gyr_w, pr.age_gyr_d)[0, 1]:+.2f}; W - DSEP4 median "
           f"{(pr.age_gyr_w - pr.age_gyr_d).median():+.2f} (16-84 % {(pr.age_gyr_w - pr.age_gyr_d).quantile(.16):+.2f} .. "
           f"{(pr.age_gyr_w - pr.age_gyr_d).quantile(.84):+.2f}); both passing {ok.sum()} sets: {(pr.age_gyr_w - pr.age_gyr_d)[ok].median():+.2f}")
out.append(f"per-set best z: corr(W, DSEP4) {np.corrcoef(pr.z_w, pr.z_d)[0, 1]:+.2f}; W - DSEP4 median {(pr.z_w - pr.z_d).median():+.2f}; "
           f"per-set best E: W {pr.extinction_ebv_w.median():.3f}, DSEP4 {pr.extinction_ebv_d.median():.3f}")
for c in ("CMIXLA", "FeH", "alphafe", "FGRY", "FGRZ", "KTTAU", "Y"):
    if c in pr:
        out.append(f"   W - DSEP4 best age vs {c}: r {np.corrcoef(pr[c], pr.age_gyr_w - pr.age_gyr_d)[0, 1]:+.2f}")

# (3) per-set isochrone offsets
bc = BCTable(f"{S}/m15_grid_d4/inputs/bc_mist_acs_wfc_fehm225.npz")


def feat(m, v, c):
    o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    tip = int(np.argmin(v)); m, v, c = m[:tip + 1], v[:tip + 1], c[:tip + 1]
    i = int(np.argmin(np.where(m < 1.2, c, 9)))
    vm, cm, mm = v[:i + 1], c[:i + 1], m[:i + 1]; oo = np.argsort(vm)
    k = np.maximum.accumulate(c[i:] - c[i]); u, idx = np.unique(k, return_index=True)
    j = i + int(np.argmax(c[i:] >= c[i] + 0.05)); vg, cg = v[j:], c[j:]; og = np.argsort(vg)
    return np.array([np.interp(4.6, vm[oo], cm[oo]), np.interp(4.6, vm[oo], mm[oo]), np.interp(0.03, u, v[i:][idx]),
                     np.interp(2.0, vg[og], cg[og])])


rows = []
for r in d4runs[:60]:
    for a in (13.0, 14.0):
        try:
            fw = feat(*mags(w_block(f"/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m15w1000/{r}/isos/isochrones_example.txt", a), bc))
            t, rr = select_age(read_isochrones(f"/dartfs-hpc/scratch/f007058/M15/iso_dsep4mc/{r}/isos/isochrones_example.txt"), a, True)
            fd = feat(*mags(rr[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy(), bc))
            rows.append(dict(run=r, age=a, ms=fw[0] - fd[0], mass=fw[1] - fd[1], sgb=fw[2] - fd[2], rgb=fw[3] - fd[3]))
        except Exception:                                          # noqa: BLE001
            pass
iso = pd.DataFrame(rows).join(mc, on="run")
for a, x in iso.groupby("age"):
    out.append(f"isochrone offsets W - DSEP4 at {a:.0f} Gyr ({len(x)} sets): " + "; ".join(
        f"{q} median {x[q].median():+.4f}, set-to-set sd {x[q].std():.4f}" for q in ("ms", "mass", "sgb", "rgb")))
    for q in ("ms", "sgb"):
        out.append(f"   {q} vs inputs: " + " ".join(f"{c} {np.corrcoef(x[c], x[q])[0, 1]:+.2f}" for c in ("CMIXLA", "FeH", "alphafe", "FGRY", "FGRZ", "Y")))
txt = "\n".join(out); open(f"{HERE}/m15_perset.txt", "w").write(txt + "\n"); print(txt)

fig, axs = plt.subplots(1, 4, figsize=(19, 4.8))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
j = np.random.default_rng(0).uniform(-0.04, 0.04, (2, len(pr)))
ax = axs[0]
ax.scatter(pr.age_gyr_d + j[0], pr.age_gyr_w + j[1], s=9, color="#b4b2a9", lw=0, label="either fails (z > 3)")
ax.scatter(pr.age_gyr_d[ok] + j[0][ok.values], pr.age_gyr_w[ok] + j[1][ok.values], s=16, color=INK, lw=0, label="both pass")
ax.plot([10, 15], [10, 15], color=MUTED, ls="--", lw=1); ax.set_xlabel("best age, real DSEP4 tracks", color=INK); ax.set_ylabel("best age, W", color=INK)
ax.set_title("Same set: best age", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=8)
ax = axs[1]
ax.scatter(pr.z_d, pr.z_w, s=9, color="#257de0", lw=0); ax.plot([0, 12], [0, 12], color=MUTED, ls="--", lw=1)
ax.set_xlim(1.5, 12); ax.set_ylim(1.5, 12); ax.set_xlabel("best z, real DSEP4", color=INK); ax.set_ylabel("best z, W", color=INK)
ax.set_title("Same set: fit quality", fontsize=10, color=INK, loc="left")
for ax, q, lab in ((axs[2], "ms", "W − DSEP4 MS colour at M606 4.6"), (axs[3], "sgb", "W − DSEP4 SGB M606 (turnoff colour + 0.03)")):
    for a, col in ((13.0, "#9fc5f0"), (14.0, "#1a4f9c")):
        x = iso[iso.age == a]
        ax.scatter(x.CMIXLA, x[q], s=14, color=col, lw=0, label=f"{a:.0f} Gyr")
    ax.axhline(0, color=MUTED, lw=0.8); ax.set_xlabel("mixing length α_MLT of the set", color=INK); ax.set_ylabel(lab, color=INK)
    ax.set_title("per set, against mixing length", fontsize=10, color=INK, loc="left"); ax.legend(frameon=False, fontsize=8)
fig.suptitle("M15, W vs real DSEP4 tracks set by set (same 500 sets, MIST colours, μ 15.30–15.60, E 0–0.12, ages ≤ 15)",
             fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.04, right=0.99, top=0.85, bottom=0.13, wspace=0.27)
fig.savefig(f"{HERE}/m15_perset.png", dpi=125, facecolor="white")
