#!/usr/bin/env python3
"""The 0.69/0.70 Msun physics switch in DSEP (FreeEOS + finer numerics below 0.691 Msun, the medium-mass namelist above; the
same rule in our DSEP4, Ying's code and W's training runner): magnitude against mass read straight from the 52 fine tracks
of one M30 set at 12, 14, 16 Gyr (Ying's colours at the set's composition), with quadratic fits on each side, and what it
does to the star counts (stars per 0.1 mag, IMF M^-0.8) of the isochrone rebuilt from the same tracks (PCHIP in mass), next
to W for the same physics.
    seam.py [RUN] -> seam.png"""
import sys, os, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
sys.argv = [sys.argv[0]] + sys.argv[1:]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "see_it.py")).read().split("out = []")[0])
r = SHOW; bc = bc_of(r); T = _tracks(r)
fig, axs = plt.subplots(1, 3, figsize=(18, 5.4))
for ax in axs:
    ax.spines[["top", "right"]].set_visible(False); ax.spines[["left", "bottom"]].set_color(MUTED); ax.tick_params(colors=MUTED, labelsize=9)
cols = {12.0: "#9fc5f0", 14.0: "#4f94e0", 16.0: "#1a4f9c"}
for age, col in cols.items():
    pts = []
    for m, a in T.items():
        if not (0.615 < m < 0.735) or age * 1e9 > a[:, 0].max():
            continue
        k = np.searchsorted(a[:, 0], age * 1e9); f = (age * 1e9 - a[k - 1, 0]) / (a[k, 0] - a[k - 1, 0]); x = a[k - 1, 1:4] + f * (a[k, 1:4] - a[k - 1, 1:4])
        _, v6, _ = mags(np.array([[m, x[2], x[0], x[1]]]), bc); pts.append((m, float(np.asarray(v6)[0])))
    p = np.array(pts); R_ = real(r, age, bc); mto = R_[0][int(np.argmin(np.where(R_[0] < 1.2, R_[2], 9)))]
    p = p[p[:, 0] < mto - 0.004]
    lo, hi = p[p[:, 0] < 0.695], p[p[:, 0] > 0.695]
    fl = np.polyfit(lo[-4:, 0], lo[-4:, 1], 2); xs = np.linspace(0.655, 0.72, 50)
    axs[0].plot(p[:, 0], p[:, 1], "o", color=col, ms=6, label=f"{age:.0f} Gyr tracks")
    axs[0].plot(xs[xs < 0.70], np.polyval(fl, xs[xs < 0.70]), color=col, lw=1, ls="--")
    if len(hi) >= 2:
        fh = np.polyfit(hi[:, 0], hi[:, 1], min(2, len(hi) - 1)); axs[0].plot(xs[xs > 0.69], np.polyval(fh, xs[xs > 0.69]), color=col, lw=1)
        step = np.polyval(fh, 0.695) - np.polyval(fl, 0.695)
        axs[1].plot(age, step, "o", ms=10, color=col)
    l_r = lf(R_); l_w = lf(wiso(r, age, bc))
    axs[2].step(REL, l_r - l_w, where="mid", color=col, lw=2, label=f"{age:.0f} Gyr")
    # mark where the switch mass sits below the turnoff at this age
    vto = R_[1][int(np.argmin(np.where(R_[0] < 1.2, R_[2], 9)))]
    axs[2].axvline(np.interp(0.695, R_[0], R_[1]) - vto, color=col, lw=1, ls=":")
axs[0].axvline(0.695, color=MUTED, lw=0.8, ls=":"); axs[0].invert_yaxis()
axs[0].set_xlabel("stellar mass (Msun)", color=INK); axs[0].set_ylabel("M606 at the age (from the track itself)", color=INK)
axs[0].set_title(f"set {r}: each dot is one real track; dashed = trend of the FreeEOS side (< 0.69)", fontsize=10, color=INK, loc="left")
axs[0].legend(frameon=False, fontsize=9)
axs[1].set_xlabel("age (Gyr)", color=INK); axs[1].set_ylabel("brightness step at the switch (mag, + = fainter above)", color=INK)
axs[1].set_title("the step grows with age", fontsize=10, color=INK, loc="left"); axs[1].set_xlim(11, 17); axs[1].set_ylim(0, 0.1)
axs[2].axhline(0, color=MUTED, lw=0.8)
axs[2].set_xlabel("magnitude below the turnoff", color=INK); axs[2].set_ylabel("star share per 0.1 mag: real (rebuilt) − W", color=INK)
axs[2].set_title("what it does to the star counts (dotted = where the switch mass sits)", fontsize=10, color=INK, loc="left")
axs[2].legend(frameon=False, fontsize=9)
fig.suptitle("DSEP's 0.69/0.70 Msun physics switch puts a brightness step into the real tracks: it grows with age and moves "
             "toward the turnoff; W, a smooth emulator, blurs it", fontsize=12, color=INK, x=0.01, ha="left")
fig.subplots_adjust(left=0.05, right=0.99, top=0.85, bottom=0.13, wspace=0.27)
fig.savefig(os.path.join(HERE, "seam.png"), dpi=125, facecolor="white"); print("saved seam.png")
