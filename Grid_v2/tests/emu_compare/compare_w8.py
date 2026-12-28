#!/usr/bin/env python3
"""Grid_v2 DSEP4 tracks against the W emulator, W ext + age head v8 (2026-12-28; user: "compare some of the tracks to
the emulator w8 age. obviously pick one close to defaults with the talpha and alphac ... plot some of them as well").

Row choice (finished tracks only, end = tip):
  - Triple-Alpha within 0.03 of 1 and core overshoot off (alphac_used = 0): W's training grid had no core overshoot;
  - High Temp Opacity within 0.01 of 1 (it is dead in W's training grid, live in DSEP4);
  - inside W's training box: [Fe/H]_W -2.5..+0.45, mass 0.7-1.4 Msun, and STANDARD helium (delta_Y = 0, i.e.
    Y = y_prim + dY/dZ Z, as in W's training grid). A first run (v1) that allowed Y <= 0.37 showed W's age head failing
    on helium-enhanced rows (delta_Y 0.05-0.085: TAMS ages 0.1-0.3 Gyr against 3.4-3.7): those inputs are outside W's
    training grid, so they are shown separately (compare_w8_heenh.png), not in the statistics;
  - then the rows closest to W's default physics (distance over the other physics inputs, each scaled by W's label
    scale), a few per [Fe/H] bin.
Z: Grid_v2's Z comes from Brian's Z/X convention; W's grid used Martin's gs98getz (1.121 x our old getz) with
X = 1 - Z - Y. So W gets [Fe/H]_W = getz_old^-1(Z / 1.121) at the row's [a/Fe] and Y = the row's Y: same X, Y, Z.
Ages compared at the pyeep 1.4 primary EEPs found directly in each DSEP4 history:
  296 Xc/Xc_ZAMS = 0.5, 370 Xc/Xc_ZAMS = 0.01, 454 TAMS (Xc <= 1e-12), 1017 log(L_He/L) = -4, 1055 log(L_He/L) = -2 (tip).
DSEP4 writes linear L_H and L_He under log_LH/log_LHe; they are converted here. ZAMS: first model with L_H/L >= 0.99.
Also: where the tracks stop (final log(L_He/L), log L and time between log(L_He/L) = -2 and the last model).
   compare_w8.py [--n-plot 2] [--n-stat 10] [--before "2026-12-28 13:11"]   (rows per [Fe/H] bin plotted / used in the
   statistics; only rows whose status file was written before --before, so a re-run picks the same rows)
   Output: compare_w8.txt, compare_w8_tracks.png, compare_w8_summary.png, compare_w8_heenh.png, compare_w8_stop.png"""
import argparse
import glob
import gzip
import json
import os
import subprocess
import sys

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "4")
G = "/dartfs-hpc/scratch/f007058/Grid_v2"
OUT = f"{G}/tests/emu_compare"
N = "/dartfs-hpc/scratch/f007058/emul_W14/CONF1DENCE-W_5fc61d1"
GETZ_OLD = "/dartfs-hpc/scratch/f007058/emul_W14/gs98getz"        # our old getz (md5 ef636f35); Martin's = 1.121 x it
sys.path.insert(0, N)
import torch  # noqa: E402
torch.set_num_threads(4)
import predict_W  # noqa: E402

predict_W.MODELS["v14"]["age"] = f"{N}/data/model/DSEE_W_v14/age_head_v8.pt"
PRIM = [(296, "Xc 0.5"), (370, "Xc 0.01"), (454, "TAMS"), (1017, "logLHe/L -4"), (1055, "tip (-2)")]
BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#1f1f1f", "#6b6b6b", "#e6e6e6"


def getz_old(feh, afe):
    return float(subprocess.run([GETZ_OLD, f"{feh:.6f}", f"{afe:.6f}"], capture_output=True, text=True).stdout)


def feh_for_z(z, afe, lo=-4.5, hi=1.0):
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if getz_old(mid, afe) < z else (lo, mid)
    return 0.5 * (lo + hi)


def read_status(before):
    S = {}
    for f in glob.glob(f"{G}/status/*/*.txt"):
        if os.path.getmtime(f) >= before:
            continue
        s = open(f).read().split()
        d = dict(x.split("=", 1) for x in s[1:] if "=" in x)
        S[int(s[0])] = d
    return S


def read_hist(row, mc):
    p = f"{G}/tracks/{row // 1024:03d}/m{mc}.gz"
    with gzip.open(p, "rt") as fh:
        lines = fh.read().split("\n")
    names = lines[5].split()
    a = np.array([[float(x) for x in l.split()] for l in lines[6:] if l.strip()])
    h = {n: a[:, i] for i, n in enumerate(names)}
    L = 10 ** h["log_L"]
    with np.errstate(divide="ignore"):
        h["lhe_l"] = np.where(h["log_LHe"] > 0, np.log10(np.clip(h["log_LHe"], 1e-300, None)) - h["log_L"], -99.0)
        h["lh_frac"] = h["log_LH"] / L
    return h


def cross_age(age, y, target, start=0, rising=True):
    """Age where y first crosses target after index start (linear in age)."""
    for i in range(max(start, 1), len(y)):
        a, b = y[i - 1], y[i]
        if (rising and a < target <= b) or ((not rising) and a > target >= b):
            return age[i - 1] + (target - a) / (b - a) * (age[i] - age[i - 1]), i
    return np.nan, None


def dsep_primaries(h):
    age = h["star_age"]; xc = h["center_h1"]
    iz = int(np.argmax(h["lh_frac"] >= 0.99)) if (h["lh_frac"] >= 0.99).any() else 0
    xz = xc[iz]
    out = {"ZAMS": age[iz]}
    a5, _ = cross_age(age, xc / xz, 0.5, iz, rising=False)
    a01, _ = cross_age(age, xc / xz, 0.01, iz, rising=False)
    it = np.argmax(xc <= 1e-12) if (xc <= 1e-12).any() else None
    a4, i4 = cross_age(age, h["lhe_l"], -4.0, it or iz, rising=True)
    a2, _ = cross_age(age, h["lhe_l"], -2.0, i4 or iz, rising=True)
    return {296: a5, 370: a01, 454: age[it] if it is not None else np.nan, 1017: a4, 1055: a2}, xz


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-plot", type=int, default=2)
    ap.add_argument("--n-stat", type=int, default=10)
    ap.add_argument("--before", default="2026-12-28 13:11", help="use rows finished before this time ('now' for all)")
    a = ap.parse_args()
    cols = json.load(open(f"{G}/env/columns.json")); D = np.load(f"{G}/env/design.npy", mmap_mode="r")
    fmt = json.load(open(f"{N}/data/format/DSEE_mcdsep_eep14_format.json"))
    lh, ldef, lsc, lsk = fmt["label_header"], fmt["label_default"], fmt["label_scale"], fmt["label_scaler"]
    ci = {c: i for i, c in enumerate(cols)}
    import time
    S = read_status(time.time() if a.before == "now" else time.mktime(time.strptime(a.before, "%Y-%m-%d %H:%M")))
    tip = [r for r, d in S.items() if d.get("end") == "tip" and d.get("mc_read") == "1"]
    print(f"finished tip rows with Monte Carlo read: {len(tip)}", flush=True)

    # ---- where the tracks stop: every 10th tip row
    stop = []
    for r in tip[::10]:
        h = read_hist(r, int(S[r]["mc"]))
        ok = h["lhe_l"] > -99
        i2 = np.argmax(h["lhe_l"] >= -2.0) if (h["lhe_l"] >= -2.0).any() else None
        stop.append((r, D[r, ci["mass"]], h["lhe_l"][-1], h["log_L"][-1],
                     h["log_L"][-1] - h["log_L"][i2] if i2 is not None else np.nan,
                     (h["star_age"][-1] - h["star_age"][i2]) if i2 is not None else np.nan, h["he_core_mass"][-1]))
    stop = np.array(stop)

    # ---- row choice
    skip = {"FeH", "He Abundance", "AlphaFe", "Triple-Alpha", "Core Overshooting", "High Temp Opacity",
            "Surface Boundary Condition"}
    def dist(r):
        s = 0.0
        for j, n in enumerate(lh[:22]):
            if n in skip:
                continue
            x = D[r, ci[n]]
            if lsk[j] == "normal":
                s += ((x - lsc[j][0]) / lsc[j][1]) ** 2
            elif lsk[j] == "linear_rescale":
                s += ((x - ldef[j]) / (lsc[j][1] - lsc[j][0]) * 4) ** 2     # range ~ 4 sigma
        return np.sqrt(s)
    cand = []
    for r in tip:
        d = S[r]
        if abs(D[r, ci["Triple-Alpha"]] - 1) > 0.03 or float(d.get("alphac_used", 1)) > 0.0:
            continue
        if abs(D[r, ci["High Temp Opacity"]] - 1) > 0.01:
            continue
        m = D[r, ci["mass"]]
        if not (0.7 <= m <= 1.4):
            continue
        cand.append(r)
    std = [r for r in cand if D[r, ci["delta_Y"]] < 1e-9]
    enh = [r for r in cand if D[r, ci["delta_Y"]] > 0.03]
    print(f"candidates (triple-alpha, overshoot off, high-T opacity, mass): {len(cand)}; standard helium {len(std)}, "
          f"enhanced (delta_Y > 0.03) {len(enh)}", flush=True)
    rows, plot_rows = [], []
    for lo, hi in [(-2.5, -1.8), (-1.8, -1.0), (-1.0, -0.3), (-0.3, 0.45)]:
        c = sorted((dist(r), r) for r in std if lo <= D[r, ci["FeH"]] < hi)
        rows += [r for _, r in c[:a.n_stat]]; plot_rows += [r for _, r in c[:a.n_plot]]
    enh_rows = [r for _, r in sorted((dist(r), r) for r in enh if -2.5 <= D[r, ci["FeH"]] < 0.45)[:4]]
    rows += enh_rows

    W = predict_W.WEmulator(); AH = predict_W.AgeHead()
    eeps = np.arange(202, 1056)
    res = []
    for r in rows:
        mc = int(S[r]["mc"]); m = float(D[r, ci["mass"]]); afe = float(D[r, ci["AlphaFe"]]); z = float(D[r, ci["Z"]])
        fw = feh_for_z(z / 1.121, afe)
        phys = np.array([D[r, ci[n]] if n in ci else ldef[j] for j, n in enumerate(lh)], dtype=float)
        phys[0] = fw
        out = W.predict(eep=eeps, mass=m, phys=phys)
        agew = AH.age_gyr(eeps, m, phys[:22])
        h = read_hist(r, mc)
        prim, xz = dsep_primaries(h)
        res.append(dict(enh=r in enh_rows, row=r, mc=mc, mass=m, feh=float(D[r, ci["FeH"]]), fehw=fw, afe=afe, z=z, y=float(D[r, ci["He Abundance"]]),
                        ml=float(D[r, ci["Mixing Length"]]), sbc=int(D[r, ci["Surface Boundary Condition"]]),
                        ta=float(D[r, ci["Triple-Alpha"]]), dist=dist(r), h=h, wL=np.asarray(out["log_L"]),
                        wT=np.asarray(out["log_Teff"]), wage=np.asarray(agew),
                        prim={e: (prim[e] / 1e9, float(np.asarray(agew)[e - 202])) for e, _ in PRIM}))
        print(f"row {r} done", flush=True)

    # ---- table
    L = []
    L.append(f"Grid_v2 DSEP4 tracks vs W ext + age head v8 ({len(rows) - len(enh_rows)} standard-helium rows, "
             f"{len(enh_rows)} helium-enhanced; {len(cand)} candidates of {len(tip)} tip rows)")
    L.append("Rows: Triple-Alpha within 0.03 of 1, core overshoot off, High-T opacity within 0.01 of 1, mass 0.7-1.4; "
             "closest to W's default physics per [Fe/H] bin. W fed [Fe/H]_W = getz_old^-1(Z/1.121) and the row's Y.")
    L.append("Standard helium (delta_Y = 0, inside W's training grid):")
    L.append("")
    L.append(f"{'row':>6} {'M':>6} {'[Fe/H]':>7} {'FeH_W':>7} {'[a/Fe]':>6} {'Y':>6} {'MLT':>5} {'SBC':>3} {'3a':>5} {'dist':>5}  "
             + "  ".join(f"{lab:>22s}" for _, lab in PRIM))
    L.append(f"{'':>6} {'':>6} {'':>7} {'':>7} {'':>6} {'':>6} {'':>5} {'':>3} {'':>5} {'':>5}  "
             + "  ".join(f"{'DSEP4  W8   W-D %':>22s}" for _ in PRIM))
    allp = {e: [] for e, _ in PRIM}
    head = False
    for q in sorted(res, key=lambda q: q["enh"]):
        if q["enh"] and not head:
            L.append("Helium-enhanced (delta_Y > 0.03, OUTSIDE W's training grid; not in the medians):"); head = True
        cells = []
        for e, _ in PRIM:
            d4, w = q["prim"][e]
            dp = 100 * (w - d4) / d4 if np.isfinite(d4) else np.nan
            if not q["enh"]:
                allp[e].append(dp)
            cells.append(f"{d4:7.3f} {w:7.3f} {dp:+6.1f}")
        L.append(f"{q['row']:6d} {q['mass']:6.3f} {q['feh']:+7.2f} {q['fehw']:+7.2f} {q['afe']:+6.2f} {q['y']:6.3f} {q['ml']:5.2f} "
                 f"{q['sbc']:3d} {q['ta']:5.3f} {q['dist']:5.2f}  " + "  ".join(f"{c:>22s}" for c in cells))
    L.append("")
    L.append(f"standard helium, n = {len(allp[1055])}: (W - DSEP4)/DSEP4 [%] median (5-95%)")
    for e, lab in PRIM:
        v = np.array(allp[e]); v = v[np.isfinite(v)]
        L.append(f"  {lab:12s} {np.median(v):+6.2f}  ({np.percentile(v, 5):+.2f} .. {np.percentile(v, 95):+.2f}), max |d| {np.abs(v).max():.2f}")
    L.append("")
    L.append(f"Where the tracks stop (every 10th tip row, n = {len(stop)}):")
    L.append(f"  final log(L_He/L): median {np.median(stop[:, 2]):+.3f}, 5-95% {np.percentile(stop[:, 2], 5):+.3f} .. "
             f"{np.percentile(stop[:, 2], 95):+.3f}")
    L.append(f"  log L rise from log(L_He/L) = -2 to the last model: median {np.nanmedian(stop[:, 4]):.4f} dex, "
             f"95% {np.nanpercentile(stop[:, 4], 95):.4f}, max {np.nanmax(stop[:, 4]):.4f}")
    L.append(f"  time from log(L_He/L) = -2 to the last model: median {np.nanmedian(stop[:, 5]) / 1e3:.1f} kyr, "
             f"95% {np.nanpercentile(stop[:, 5], 95) / 1e3:.1f} kyr")
    L.append(f"  final He core: median {np.median(stop[:, 6]):.3f} Msun, 5-95% {np.percentile(stop[:, 6], 5):.3f} .. "
             f"{np.percentile(stop[:, 6], 95):.3f}")
    open(f"{OUT}/compare_w8.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))

    # ---- figures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                         "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})

    def track_fig(sel, fname, title):
        n = len(sel)
        fig, ax = plt.subplots(n, 2, figsize=(10, 2.5 * n), constrained_layout=True)
        ax = np.atleast_2d(ax)
        for k, q in enumerate(sel):
            h = q["h"]; i0 = int(np.argmax(h["lh_frac"] >= 0.99))
            a0, a1 = ax[k]
            a0.plot(h["log_Teff"][i0:], h["log_L"][i0:], color=BLUE, lw=1.6, label="DSEP4 track (Grid_v2)")
            a0.plot(q["wT"], q["wL"], color=ORANGE, lw=1.6, ls=(0, (4, 2)), label="W8 emulator")
            a0.invert_xaxis(); a0.set_xlabel("log Teff"); a0.set_ylabel("log L/Lsun")
            a0.set_title(f"row {q['row']}: M {q['mass']:.3f}, [Fe/H] {q['feh']:+.2f} (W {q['fehw']:+.2f}), "
                         f"[a/Fe] {q['afe']:+.1f}, Y {q['y']:.3f}, MLT {q['ml']:.2f}, SBC {q['sbc']}",
                         fontsize=8.5, color=INK, loc="left")
            a1.plot(h["star_age"][i0:] / 1e9, h["log_L"][i0:], color=BLUE, lw=1.6)
            a1.plot(q["wage"], q["wL"], color=ORANGE, lw=1.6, ls=(0, (4, 2)))
            tams_d, tams_w = q["prim"][454]; tip_d, tip_w = q["prim"][1055]
            a1.text(0.02, 0.95, f"TAMS  DSEP4 {tams_d:.2f}  W8 {tams_w:.2f} Gyr ({100 * (tams_w - tams_d) / tams_d:+.1f}%)\n"
                    f"tip     DSEP4 {tip_d:.2f}  W8 {tip_w:.2f} Gyr ({100 * (tip_w - tip_d) / tip_d:+.1f}%)",
                    transform=a1.transAxes, va="top", fontsize=8, color=INK)
            a1.set_xlabel("age (Gyr)"); a1.set_ylabel("log L/Lsun")
            a1.set_xlim(0, max(tip_d if np.isfinite(tip_d) else 0, tip_w) * 1.04)
            if k == 0:
                a0.legend(loc="upper left", frameon=False, fontsize=8)
        fig.suptitle(title, fontsize=9, color=INK)
        fig.savefig(f"{OUT}/{fname}", dpi=150)
        plt.close(fig)

    std_res = [q for q in res if not q["enh"]]
    track_fig([q for q in std_res if q["row"] in plot_rows], "compare_w8_tracks.png",
              "Grid_v2 DSEP4 tracks (Monte Carlo on, standard helium, triple-alpha ~1, no core overshoot) vs W ext + age head v8")
    track_fig([q for q in res if q["enh"]], "compare_w8_heenh.png",
              "Helium-enhanced Grid_v2 tracks (delta_Y > 0.03): OUTSIDE W's training grid (Y = y_prim + dY/dZ Z only)")

    # summary: % age difference at each primary for every standard-helium row, by [Fe/H]
    fig, ax = plt.subplots(figsize=(8, 3.6), constrained_layout=True)
    fe = np.array([q["feh"] for q in std_res])
    for k, (e, lab) in enumerate(PRIM):
        v = np.array([100 * (q["prim"][e][1] - q["prim"][e][0]) / q["prim"][e][0] for q in std_res])
        x = k + (fe - fe.min()) / max(np.ptp(fe), 1e-9) * 0.6 - 0.3
        ax.scatter(x, v, s=18, color=BLUE, edgecolor="white", linewidth=0.6, zorder=3)
        ax.plot([k - 0.35, k + 0.35], [np.nanmedian(v)] * 2, color=INK, lw=1.4, zorder=4)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xticks(range(len(PRIM))); ax.set_xticklabels([f"{lab}\nEEP {e}" for e, lab in PRIM])
    ax.set_ylabel("W8 age - DSEP4 age (%)")
    ax.set_title(f"{len(std_res)} standard-helium tracks; within each column [Fe/H] runs left (-2.5) to right (+0.45); "
                 "black bar = median", loc="left", fontsize=8.5, color=INK)
    fig.savefig(f"{OUT}/compare_w8_summary.png", dpi=150)
    plt.close(fig)

    # where the tracks stop
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4), constrained_layout=True)
    out2 = np.sum(stop[:, 2] > -1.7)
    ax[0].hist(np.clip(stop[:, 2], -2.05, -1.7), bins=np.arange(-2.05, -1.695, 0.01), color=BLUE, edgecolor="white", linewidth=0.5)
    ax[0].axvline(-2.0, color=INK2, lw=1, ls="--")
    ax[0].axvline(-1.9, color=INK, lw=1, ls=":")
    ax[0].text(0.97, 0.95, "dashed  -2.0: pyeep tip EEP 1055 =\n             upstream DSEP4 stop (1%)\ndotted  -1.9: our stop (1.26%)",
               transform=ax[0].transAxes, fontsize=7.5, color=INK, va="top", ha="right", family="monospace")
    ax[0].set_xlabel(f"final model log(L_He/L)  ({out2} tracks above -1.7 piled in the last bin)")
    ax[0].set_ylabel("tracks"); ax[0].set_title(f"where the tracks stop ({len(stop)} tip tracks)", loc="left", fontsize=9)
    d = stop[:, 4] * 1000
    ax[1].hist(np.clip(d, -0.5, 1.0), bins=np.arange(-0.5, 1.01, 0.05), color=BLUE, edgecolor="white", linewidth=0.5)
    ax[1].set_xlabel("log L gained between log(L_He/L) = -2 and the last model (mdex)"); ax[1].set_ylabel("tracks")
    ax[1].set_title(f"luminosity past the tip EEP: median {np.nanmedian(d):.3f} mdex, max {np.nanmax(d):.2f}", loc="left", fontsize=9)
    fig.savefig(f"{OUT}/compare_w8_stop.png", dpi=150)
    plt.close(fig)
    print("figures written", flush=True)


if __name__ == "__main__":
    main()
