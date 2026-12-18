#!/usr/bin/env python3
"""Make the W-vs-real difference visible (M30; W Ying-matched = iso_wym, real = fine-mass DSEP4 M30_fine; same physics;
Ying's colours at the set's composition; absolute magnitudes).
  row 1  the turnoff region of one set at 12 and 16 Gyr: real track (black) and W (blue, drawn 0.04 mag to the right so
         the two can be read side by side). Dots every 0.005 Msun, labels every 0.01 Msun: the same masses on both.
  row 2  stars per 0.1 mag below the turnoff (IMF dN/dM ~ M^-0.8, isochrone only), aligned at each isochrone's turnoff
         magnitude and normalised over turnoff - 1.5 .. turnoff + 1.8 mag: real tracks at 12-16 Gyr (grey, light ->
         dark) and W at 12 and 16 Gyr (blue).
  row 3  "W at age t looks like real tracks at age t'": for every set, the real-track age whose star-count shape is
         closest to W's at t (least squares over the row-2 bins); median and 16-84 % over the sets.
    see_it.py [RUN] -> see_it.png, see_it.txt"""
import glob, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"; H = f"{E8}/lit_fits/hypo"; F = f"{E8}/lit_fits/fits"
sys.path.insert(0, f"{H}/code"); sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from feat import BCTable, mags, w_block                               # noqa: E402
from hypo_rescore import read_var                                     # noqa: E402
from isochronetoolbox.scmd.model import read_isochrones, select_age  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); INK, MUTED = "#1a1a1a", "#5f5e5a"; BLUE = "#257de0"
RUNS = [int(x) for x in open(f"{HERE}/overlap25.runs").read().split()]
RUNS = [r for r in RUNS if len(glob.glob(f"{F}/M30_D4F/units/{r}/*.ks.csv")) >= 7 or os.path.exists(f"/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/iso/{r}/isos/isochrones_example.txt")]
SHOW = int(sys.argv[1]) if len(sys.argv) > 1 else RUNS[0]
REL = np.arange(-1.5, 1.81, 0.1)                       # magnitude relative to the turnoff
REAL_CACHE = {}


def bc_of(run):
    v = read_var(f"{HERE}/var_d4f/varfeh-231.{run}")
    p = f"{H}/t9/bc/bc_vcs_feh{round(v['FeH'], 2):+.2f}_afe{round(v['alphafe'], 2):+.2f}.npz"
    if not os.path.exists(p):
        import subprocess
        subprocess.run([sys.executable, f"{H}/t9/make_vcs_bc.py", f"{round(v['FeH'], 2):.2f}", f"{round(v['alphafe'], 2):.2f}", p], check=True, capture_output=True)
    return BCTable(p)


def sort_tip(m, v, c):
    m, v, c = (np.asarray(a) for a in (m, v, c)); o = np.argsort(m); m, v, c = m[o], v[o], c[o]
    t = int(np.argmin(v)); return m[:t + 1], v[:t + 1], c[:t + 1]


TRK = {}


def _tracks(run):
    if run not in TRK:
        import gzip
        D = f"/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/tracks/{run}"
        T = {}
        for f in sorted(os.listdir(D)):
            if f.startswith("iso_m") and f.endswith(".gz"):
                T[int(f[5:9]) / 1000] = np.array([[float(x) for x in l.split()[:5]] for l in gzip.open(f"{D}/{f}", "rt")
                                                  if l.strip() and not l.lstrip().startswith("#") and len(l.split()) == 12 and l.split()[0][0].isdigit()])
        TRK[run] = dict(sorted(T.items()))
    return TRK[run]


def real(run, age, bc):
    """pyeep isochrone with every point below (turnoff mass - 0.005) replaced by the tracks evaluated at the age
    (trackfix.py: pyeep misses its own tracks on the main sequence above 14 Gyr; above the turnoff it matches them)"""
    if run not in REAL_CACHE:
        REAL_CACHE[run] = read_isochrones(f"/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/iso/{run}/isos/isochrones_example.txt")
    t, r = select_age(REAL_CACHE[run], age, True)
    if abs(t - age * 1e9) > 1e6:
        return None
    q = r[["initial_mass", "log_L", "log_Teff", "log_g"]].to_numpy(); q = q[np.argsort(q[:, 0])]
    m0, v0, c0 = (np.asarray(x) for x in mags(q, bc)); mto = m0[int(np.argmin(np.where(m0 < 1.2, c0, 9)))]
    ms, vals = [], []
    for m, a in _tracks(run).items():
        if age * 1e9 > a[:, 0].max():
            continue
        k = np.searchsorted(a[:, 0], age * 1e9); f = (age * 1e9 - a[k - 1, 0]) / (a[k, 0] - a[k - 1, 0])
        ms.append(m); vals.append(a[k - 1, 1:4] + f * (a[k, 1:4] - a[k - 1, 1:4]))
    ms, vals = np.array(ms), np.array(vals)
    sel = (q[:, 0] < mto - 0.005) & (q[:, 0] >= ms.min()) & (q[:, 0] <= ms.max())
    from scipy.interpolate import PchipInterpolator   # smooth in mass (linear joins put steps into the star counts)
    q[sel, 1] = PchipInterpolator(ms, vals[:, 2])(q[sel, 0]); q[sel, 2] = PchipInterpolator(ms, vals[:, 0])(q[sel, 0]); q[sel, 3] = PchipInterpolator(ms, vals[:, 1])(q[sel, 0])
    return sort_tip(*mags(q, bc))


def wiso(run, age, bc):
    return sort_tip(*mags(w_block(f"{HERE}/iso_wym/{run}/isos/isochrones_example.txt", age), bc))


def lf(iso):
    m, v, c = iso
    i = int(np.argmin(np.where(m < 1.2, c, 9))); vto = v[i]
    mm = np.linspace(m[0], m[-1], 400000); vv = np.interp(mm, m, v) - vto
    h, _ = np.histogram(vv, bins=np.r_[REL - 0.05, REL[-1] + 0.05], weights=mm ** -0.8)
    return h / h.sum()


out = []
fig = plt.figure(figsize=(18, 24)); gs = fig.add_gridspec(4, 2, height_ratios=[1.2, 1.2, 1, 0.9])
bc = bc_of(SHOW)
for j, age in enumerate((12.0, 16.0)):
    ax = fig.add_subplot(gs[j, 0])
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    R, W = real(SHOW, age, bc), wiso(SHOW, age, bc)
    i = int(np.argmin(np.where(R[0] < 1.2, R[2], 9))); mto, vto, cto = R[0][i], R[1][i], R[2][i]
    for (m, v, c), col, dx, lab in ((R, INK, 0.0, "real DSEP4 track (fine masses)"), (W, BLUE, 0.04, "W emulator (drawn +0.04 mag right)")):
        ax.plot(c + dx, v, color=col, lw=2, label=lab)
        for M in np.arange(round(mto - 0.10, 3), mto + 0.0051, 0.005):
            x, y = np.interp(M, m, c) + dx, np.interp(M, m, v)
            big = abs((M * 1000) % 10) < 1e-6 or abs((M * 1000) % 10 - 10) < 1e-6
            ax.plot(x, y, "o", ms=6 if big else 3.5, color=col, mec="white", mew=0.5, zorder=3)
            if big and col == INK:
                ax.annotate(f"{M:.2f}", (x, y), xytext=(-34, -3), textcoords="offset points", fontsize=8, color=MUTED)
        # connect the same masses with thin lines, so a shift along the sequence shows as a slanted connector
    for M in np.arange(round(mto - 0.10, 2), mto + 0.0001, 0.01):
        ax.plot([np.interp(M, R[0], R[2]), np.interp(M, W[0], W[2]) + 0.04], [np.interp(M, R[0], R[1]), np.interp(M, W[0], W[1])],
                color="#b4b2a9", lw=0.8, zorder=1)
    ax.set_xlim(cto - 0.03, cto + 0.20); ax.set_ylim(vto + 1.9, vto - 1.0)
    ax.set_xlabel("F606W − F814W (Ying's colours)", color=INK); ax.set_ylabel("M606", color=INK)
    ax.set_title(f"set {SHOW}, {age:.0f} Gyr: dots every 0.005 Msun on both; grey lines join equal masses "
                 "(level = same magnitude)", fontsize=10, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower right")

    # turnoff + subgiant branch zoom: unshifted, markers at equal steps of mass from the turnoff to the base of the giant
    # branch (turnoff colour + 0.15), the same masses on both; grey connectors join equal masses
    ax = fig.add_subplot(gs[j, 1])
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
    m, v, c = R; k = i + int(np.argmax(c[i:] >= cto + 0.15)); mrgb = m[k]
    steps = np.linspace(mto - 0.004, mrgb, 13)
    for (mm_, vv_, cc_), col, lab in ((R, INK, "real tracks"), (W, BLUE, "W emulator")):
        ax.plot(cc_, vv_, color=col, lw=2, label=lab)
        for n, M in enumerate(steps):
            ax.plot(np.interp(M, mm_, cc_), np.interp(M, mm_, vv_), "o", ms=7 if n % 3 == 0 else 4, color=col, mec="white", mew=0.5, zorder=3)
    for n, M in enumerate(steps):
        x0, y0 = np.interp(M, R[0], R[2]), np.interp(M, R[0], R[1]); x1, y1 = np.interp(M, W[0], W[2]), np.interp(M, W[0], W[1])
        ax.plot([x0, x1], [y0, y1], color="#b4b2a9", lw=1.0, zorder=1)
        if n % 3 == 0:
            ax.annotate(f"{(M - mto) * 1000:+.1f}", (x0, y0), xytext=(4, 6), textcoords="offset points", fontsize=8, color=MUTED)
    ax.set_xlim(cto - 0.015, cto + 0.17); ax.set_ylim(vto + 0.45, vto - 0.75)
    ax.set_xlabel("F606W − F814W (Ying's colours)", color=INK); ax.set_ylabel("M606", color=INK)
    ax.set_title(f"{age:.0f} Gyr, turnoff and subgiant branch (no shift): dots at equal mass steps; labels = mass above the "
                 f"turnoff in 0.001 Msun (turnoff {mto:.4f}, giant-branch base {mrgb:.4f})", fontsize=9, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    ra = [np.interp(M, R[0], R[1]) for M in steps]; wa = [np.interp(M, W[0], W[1]) for M in steps]
    out.append(f"{age:.0f} Gyr set {SHOW}: turnoff mass real {mto:.4f} / W {W[0][int(np.argmin(np.where(W[0] < 1.2, W[2], 9)))]:.4f}; "
               f"TO->RGB-base mass span real {mrgb - mto:.4f}; at equal masses W - real M606 along the SGB "
               + " ".join(f"{b - a:+.3f}" for a, b in zip(ra, wa)))
# row 2: star-count shape
ax = fig.add_subplot(gs[2, :]); ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
greys = {12.0: "#d3d1c7", 13.0: "#b4b2a9", 14.0: "#888780", 15.0: "#5f5e5a", 16.0: "#2c2c2a"}
for a, g in greys.items():
    R = real(SHOW, a, bc)
    if R is not None:
        ax.step(REL, lf(R), where="mid", color=g, lw=2, label=f"real, {a:.0f} Gyr")
for a, ls in ((12.0, "--"), (16.0, "-")):
    ax.step(REL, lf(wiso(SHOW, a, bc)), where="mid", color=BLUE, lw=2.2, ls=ls, label=f"W, {a:.0f} Gyr")
ax.set_xlabel("magnitude below the turnoff (M606 − M606 at the turnoff); negative = subgiant/giant branch", color=INK)
ax.set_ylabel("fraction of stars per 0.1 mag", color=INK); ax.legend(frameon=False, fontsize=9, ncol=7, loc="upper left")
ax.set_title(f"set {SHOW}: how the stars are spread below the turnoff (this shape, not the line, carries the age)", fontsize=10, color=INK, loc="left")
# row 3: equivalent age
WAGES = np.round(np.arange(11.0, 16.51, 0.5), 1); RAGES = np.round(np.arange(9.0, 17.01, 0.1), 1)
eq = {a: [] for a in WAGES}
for r in RUNS:
    b = bc_of(r)
    try:
        RL = {t: lf(R) for t in RAGES if (R := real(r, t, b)) is not None}
        for a in WAGES:
            lw = lf(wiso(r, a, b))
            ts = np.array(list(RL)); d = np.array([np.sum((RL[t] - lw) ** 2) for t in ts])
            eq[a].append(ts[np.argmin(d)])
    except Exception as ex:                                        # noqa: BLE001
        print(r, "skip", repr(ex)[:80])
ax = fig.add_subplot(gs[3, 0]); ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
med = [np.median(eq[a]) for a in WAGES]; lo = [np.percentile(eq[a], 16) for a in WAGES]; hi = [np.percentile(eq[a], 84) for a in WAGES]
ax.fill_between(WAGES, lo, hi, color=BLUE, alpha=0.18, lw=0); ax.plot(WAGES, med, color=BLUE, lw=2.2, marker="o")
ax.plot([10.5, 17], [10.5, 17], color=MUTED, ls="--", lw=1)
ax.set_xlabel("W's age label (Gyr)", color=INK); ax.set_ylabel("real-track age with the same star-count shape (Gyr)", color=INK)
ax.set_title(f"W at age t has the star-count shape of real tracks at age t' (median, 16-84 %, {len(RUNS)} sets)", fontsize=10, color=INK, loc="left")
for a, m_ in zip(WAGES, med):
    out.append(f"W {a:4.1f} Gyr ~ real {m_:4.1f} Gyr (16-84 % {np.percentile(eq[a], 16):.1f}-{np.percentile(eq[a], 84):.1f})")
ax2 = fig.add_subplot(gs[3, 1]); ax2.axis("off")
ax2.text(0.0, 0.95, "How to read this\n\n"
         "Top rows, left: the two sequences lie on top of each other (W is drawn shifted only so you can see both).\n"
         "If the grey connectors are level, W puts each mass at the same magnitude as the real track.\n"
         "Sloping connectors = W slides that mass along the sequence.\nTop rows, right: the turnoff and subgiant branch hold only a few 0.001 Msun; the\nconnectors show where W puts the same mass there. Real tracks: pyeep above the turnoff,\nmain sequence rebuilt from the 52 tracks (pyeep misses them above 14 Gyr).\n\n"
         "Third row: the fit compares how many stars sit at each magnitude. The real tracks' shape changes\n"
         "slowly with age (grey, light = 12 Gyr to dark = 16 Gyr). Where the blue W curve falls among\n"
         "the grey ones is the age W 'looks like'.\n\n"
         "Bottom: if W followed the dashed line it would look its own age. Points below the line mean\n"
         "W's isochrone looks younger than its label, so a fit with W must pick an older label.",
         fontsize=10, color=INK, va="top", transform=ax2.transAxes)
fig.suptitle("M30: same physics, same age, same colours. W and the real tracks draw the same sequence but put the stars "
             "at slightly different places along it", fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.05, right=0.99, top=0.95, bottom=0.05, hspace=0.32, wspace=0.18)
fig.savefig(f"{HERE}/see_it.png", dpi=110, facecolor="white")
txt = "\n".join(out); open(f"{HERE}/see_it.txt", "w").write(txt + "\n"); print(txt)
