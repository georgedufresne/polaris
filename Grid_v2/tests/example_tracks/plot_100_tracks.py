"""100 example Grid_v2 tracks (user 2026-12-29: "can you make a plot of 100 example tracks?").

A random sample (fixed seed) of finished rows whose status file was written before --before, so a re-run picks the same
rows. Each track is the MESA-format history file tracks/<row//1024>/m<mc>.gz, drawn from the ZAMS (first model with
L_H/L >= 0.99; DSEP4 writes linear L_H under log_LH) to its last model. The end marker gives how the track stopped:
tip = Monte Carlo stop at log(L_3alpha/L) = -1.9 (RGB tip / He ignition), 21 Gyr = end age, early = DSEP stopped on a
numerical failure after every retry.

   plot_100_tracks.py [--n 100] [--seed 20261229] [--before "2026-12-29 00:00"]
   Output (this folder): example_tracks_100.png, example_tracks_100.txt (the table of plotted rows)
   plot_100_tracks.py --last [--n 100]   (user 2027-01-01: "the last 100 tracks that have ran")
   the N most recently finished rows with a track instead (status files in blocks changed in the last 3 h, newest first)
   Output: last_tracks_100.png, last_tracks_100.txt"""
import argparse
import gzip
import json
import os
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
OUT = f"{G}/tests/example_tracks"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
# one-hue sequential ramps (dataviz reference palette): blue steps 250 -> 700 for mass; orange for [Fe/H]
# mass in six bins (the health-report bins), blue steps 250/350/450/550/650/700: most masses are 0.6-1.6 Msun, so a
# continuous 0.2-2.25 scale left nearly every track the same blue
MBINS = [0.2, 0.6, 0.8, 1.0, 1.2, 1.6, 2.25]
BLUES = ListedColormap(["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"])
ORANGES = LinearSegmentedColormap.from_list("orange", ["#f9c19f", "#f6a06d", "#f47230", "#d85a1c", "#a84212", "#7a2e0b"])
ENDS = {"tip": ("o", "RGB tip (log L$_{3\\alpha}$/L = -1.9)"), "endage": ("s", "reached 21 Gyr"),
        "early": ("X", "stopped early (numerical failure)")}


def read_hist(row, mc):
    with gzip.open(f"{G}/tracks/{row // 1024:03d}/m{mc}.gz", "rt") as fh:
        lines = fh.read().split("\n")
    names = lines[5].split()
    a = np.array([[float(x) for x in l.split()] for l in lines[6:] if l.strip()])
    return {n: a[:, i] for i, n in enumerate(names)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261229)
    ap.add_argument("--before", default="2026-12-29 00:00")
    ap.add_argument("--last", action="store_true", help="the N most recently finished rows, not a random sample")
    a = ap.parse_args()
    before = time.mktime(time.strptime(a.before, "%Y-%m-%d %H:%M"))
    cols = json.load(open(f"{G}/env/columns.json"))
    D = np.load(f"{G}/env/design.npy", mmap_mode="r")
    c = {k: cols.index(k) for k in ["mass", "FeH", "AlphaFe", "He Abundance", "delta_Y", "Mixing Length"]}

    cand, tfin = [], {}
    if a.last:
        import sys
        from concurrent.futures import ThreadPoolExecutor
        sys.path.insert(0, f"{G}/code")
        from statusread import read_statuses
        root = f"{G}/status"
        bl = sorted(os.listdir(root))
        with ThreadPoolExecutor(48) as ex:
            mt = list(ex.map(lambda b: os.stat(f"{root}/{b}").st_mtime, bl))
        recent = [b for b, t in zip(bl, mt) if t >= time.time() - 3 * 3600]
        st = sorted(((t, int(s[0])) for s, t in read_statuses(G, with_mtime=True, blocks=recent)), reverse=True)
        tfin = {r: t for t, r in st}
        cand = [r for t, r in st]
        before = time.time() + 1
    for b in ([] if a.last else sorted(os.listdir(f"{G}/tracks"))):
        for f in os.listdir(f"{G}/tracks/{b}"):
            if f.startswith("m") and f.endswith(".gz"):
                cand.append(int(f[1:-3]) - 8388608)
    if not a.last:
        rng = np.random.default_rng(a.seed)
        rng.shuffle(cand)
    sel = []
    for row in cand:
        p = f"{G}/status/{row // 1024:03d}/{row}.txt"
        if not os.path.exists(p) or os.path.getmtime(p) >= before:
            continue
        s = open(p).read().split()
        d = dict(x.split("=", 1) for x in s[1:] if "=" in x)
        if d.get("end") not in ENDS:
            continue
        att = [x for x in d.get("attempts", "").split(",") if x]
        if not a.last and d["end"] == "early" and len(att) < 5 and not att[-1].endswith(":timeout"):
            continue   # ladder cut short by the 12-28 deadline rule (fixed 21:05); these rows are being redone
        h = read_hist(row, 8388608 + row)
        L = 10 ** h["log_L"]
        ok = h["log_LH"] / L >= 0.99
        iz = int(np.argmax(ok)) if ok.any() else 0
        sel.append(dict(row=row, end=d["end"], t=tfin.get(row, 0.0), kept=d.get("kept"), iz=iz, zams=bool(ok.any()),
                        age=h["star_age"][iz:] / 1e9, logL=h["log_L"][iz:], logT=h["log_Teff"][iz:],
                        **{k: float(D[row, i]) for k, i in c.items()}))
        if len(sel) == a.n:
            break
    sel.sort(key=lambda q: q["mass"])            # heavier tracks drawn last (on top)
    n_end = {e: sum(q["end"] == e for q in sel) for e in ENDS}

    mnorm = BoundaryNorm(MBINS, BLUES.N)
    fnorm = Normalize(float(D[:, c["FeH"]].min()), float(D[:, c["FeH"]].max()))
    fig, ax = plt.subplots(1, 3, figsize=(17, 6.2), constrained_layout=True,
                           gridspec_kw={"width_ratios": [1, 1, 1.15]})
    for k, (cm, norm, key) in enumerate([(BLUES, mnorm, "mass"), (ORANGES, fnorm, "FeH"), (BLUES, mnorm, "mass")]):
        A = ax[k]
        for q in sel:
            col = cm(norm(q[key]))
            x = q["logT"] if k < 2 else q["age"]
            A.plot(x, q["logL"], color=col, lw=0.9, alpha=0.9, solid_capstyle="round", zorder=2)
            mk = ENDS[q["end"]][0]
            A.scatter(x[-1], q["logL"][-1], marker=mk, s=22 if mk != "X" else 30, color=INK, edgecolor="white",
                      linewidth=0.6, zorder=3)
        if k < 2:
            A.invert_xaxis()
            A.set_xlabel("log T$_{eff}$ (K)", color=INK2)
        else:
            A.set_xscale("log")
            A.set_xlabel("age (Gyr, log scale)", color=INK2)
        A.set_ylabel("log L/L$_\\odot$", color=INK2)
        A.grid(True, color=GRID, lw=0.6, zorder=0)
        for sp in ("top", "right"):
            A.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            A.spines[sp].set_color(AXIS)
        A.tick_params(colors=INK2, labelsize=9)
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm), ax=A, shrink=0.8, pad=0.01, aspect=30,
                          **({"ticks": MBINS, "spacing": "uniform"} if key == "mass" else {}))
        cb.set_label("mass (M$_\\odot$)" if key == "mass" else "[Fe/H]", color=INK2)
        cb.outline.set_visible(False)
        cb.ax.tick_params(colors=INK2, labelsize=8)
    ax[0].set_title("HR diagram, coloured by mass", loc="left", fontsize=10.5, color=INK)
    ax[1].set_title("HR diagram, coloured by [Fe/H]", loc="left", fontsize=10.5, color=INK)
    ax[2].set_title("luminosity against age, coloured by mass", loc="left", fontsize=10.5, color=INK)
    handles = [Line2D([], [], ls="", marker=ENDS[e][0], color=INK, markeredgecolor="white", markersize=7,
                      label=f"{ENDS[e][1]}: {n_end[e]}") for e in ENDS]
    ax[0].legend(handles=handles, loc="lower left", frameon=False, fontsize=8.5, title="track end",
                 title_fontsize=8.5, labelcolor=INK)
    tag = "last_tracks" if a.last else "example_tracks"
    if a.last:
        t0, t1 = (time.strftime("%b %d %H:%M", time.localtime(x)) for x in (min(q["t"] for q in sel), max(q["t"] for q in sel)))
        what = f"the {len(sel)} most recently finished Grid_v2 tracks (DSEP4, Monte Carlo on; finished {t0} to {t1})"
    else:
        what = f"{len(sel)} random Grid_v2 tracks (DSEP4, Monte Carlo on; rows finished before {a.before}, seed {a.seed})"
    fig.suptitle(f"{what}, drawn from the ZAMS to the last model", fontsize=11.5, color=INK, x=0.01, ha="left")
    fig.savefig(f"{OUT}/{tag}_100.png", dpi=160)

    with open(f"{OUT}/{tag}_100.txt", "w") as fh:
        fh.write(f"# {what}; ends {n_end}\n")
        fh.write("#   row    mass   [Fe/H] [a/Fe]     Y   delta_Y   MLT  end     kept           zams_age  end_age  "
                 "end_logL end_logTeff\n")
        for q in sorted(sel, key=lambda q: q["row"]):
            fh.write(f"{q['row']:7d} {q['mass']:7.4f} {q['FeH']:+6.2f} {q['AlphaFe']:+5.1f} {q['He Abundance']:6.3f} "
                     f"{q['delta_Y']:7.4f} {q['Mixing Length']:5.2f}  {q['end']:7s} {q['kept'] or '-':14s} "
                     f"{q['age'][0]:8.4f} {q['age'][-1]:8.4f} {q['logL'][-1]:8.4f} {q['logT'][-1]:8.4f}"
                     f"{'' if q['zams'] else '  (no ZAMS: L_H/L never reached 0.99)'}\n")
    print(f"plotted {len(sel)} tracks; ends {n_end}; mass {min(q['mass'] for q in sel):.3f}-"
          f"{max(q['mass'] for q in sel):.3f}; [Fe/H] {min(q['FeH'] for q in sel):+.2f} to "
          f"{max(q['FeH'] for q in sel):+.2f}; helium-enhanced {sum(q['delta_Y'] > 1e-9 for q in sel)}; "
          f"no ZAMS {sum(not q['zams'] for q in sel)}")


if __name__ == "__main__":
    main()
