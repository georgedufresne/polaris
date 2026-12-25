#!/usr/bin/env python3
"""Bounds instead of fixed values, one fit at a time (2026-12-24; user: "find a way like bounds anything it can be in age,
distance, and reddening ... i want this to work on all the globular clusters of ying"; the emulators stay as trained).
Posterior-only: the fit's stored refined cells and its own 10,000-draw null; the strict rule (posterior_lit.variant mode
"flat": best (mu, E) cell per (set, age), 3-sd cut, null-KDE weight), with FLAT bounds (every value inside allowed equally):
  1. age ceiling scan (the main lever): ceilings 17 (none), 16, 15.5, 15, 14.5, 14 Gyr. A ceiling is justified by model
     validity, not by the answer: DSEP's 0.69/0.70 Msun EOS switch (inherited by W, H and Ying's tracks) puts a brightness
     step under the turnoff that grows with age (M30 set 20201: 0.022 mag at 12 Gyr, 0.033 at 14, 0.074 at 16; switch mass
     1.5 / 1.1 / 0.65 mag below the turnoff; compare/ymatch/seam.png), and removing it sends the old minima back to 12 Gyr
     (ymatch trackfix "noseam"). The test of a safe ceiling: the age does not move between ceilings and no weight piles up
     within 0.5 Gyr of it; if weight piles at the ceiling the age is a limit, not a result.
  2. isochrone-independent reddening and distance bounds (lit_boxes, posterior_lit.prior_of): E68 >= E68 - 3 sd, and
     mu0 = mu606 - R E68 inside +-3 sd, alone and with the ceilings.
  3. profile vs marginal over (mu, E) on the uniform 0.01 grid cells (marginalising does not remove a broad corner).
    bounds_scan.py FIT [FIT ...]   -> bounds_<FIT>.txt next to this script"""
import os, sys
import numpy as np, pandas as pd
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; sys.path.insert(0, LF)
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
C = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "source"]
CEIL = (17.0, 16.0, 15.5, 15.0, 14.5, 14.0)


def post(y, K, m0, s0, mu0, top):
    w = PL.variant(y[C[:5]], K, m0, s0, None, mode="flat")
    if w.empty:
        return "nothing passes the cut"
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = np.sum(p * w.age_gyr); sd = np.sqrt(np.sum(p * (w.age_gyr - a) ** 2))
    o = np.argsort(w.age_gyr.values); c = np.cumsum(p[o]); q = [w.age_gyr.values[o][np.searchsorted(c, v)] for v in (0.16, 0.5, 0.84)]
    near = p[w.age_gyr.values >= top - 0.5 - 1e-6].sum()
    return (f"{a:5.2f} +- {sd:.2f} Gyr (median {q[1]:.2f}, 16-84% {q[0]:.2f}-{q[2]:.2f}); within 0.5 Gyr of the ceiling {near:4.0%}"
            f"{' <- piles at the ceiling: a limit' if near > 0.2 else ''}; mu0 {np.sum(p * mu0.loc[w.index]):.3f}, E {np.sum(p * w.extinction_ebv):.3f}; "
            f"{w.simulation_id.nunique()} sets")


def scan(fit):
    V = f"{LF}/fits/{fit}_refined"
    spec = PL.SPEC.get(fit, {}); cl = spec.get("cluster", fit.split("_")[0].replace("M55A", "M55"))
    pr = PL.prior_of(cl)
    x = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=C)
    null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values; K = PL.Kernel(null); m0, s0 = null.mean(), null.std()
    mu0 = x.distance_modulus - PL.R * x.extinction_ebv
    elo = max(0.0, pr["E68"] - 3 * pr["E68_sd"]); mlo, mhi = pr["mu0"] - 3 * pr["mu0_sd"], pr["mu0"] + 3 * pr["mu0_sd"]
    out = [f"{fit} ({spec.get('model', '?')}), cluster {cl}: {x.simulation_id.nunique()} sets, ages {x.age_gyr.min():.1f}-{x.age_gyr.max():.1f}, "
           f"grid mu606 {x.distance_modulus.min():.2f}-{x.distance_modulus.max():.2f}, E {x.extinction_ebv.min():.3f}-{x.extinction_ebv.max():.3f}; "
           f"null {m0:.4f} +- {s0:.4f} (cut {m0 + 3 * s0:.4f})",
           f"literature (isochrone-independent): mu0 {pr['mu0']:.3f} +- {pr['mu0_sd']:.3f}, E68 {pr['E68']:.4f} +- {pr['E68_sd']:.4f}; "
           f"bounds used: E68 >= {elo:.4f}, mu0 {mlo:.3f}-{mhi:.3f}"]
    bounds = [("no distance/reddening bounds", np.ones(len(x), bool)),
              (f"E68 >= {elo:.3f}", (x.extinction_ebv >= elo - 1e-9).values),
              (f"E68 >= {elo:.3f} and mu0 {mlo:.2f}-{mhi:.2f}", ((x.extinction_ebv >= elo - 1e-9) & mu0.between(mlo - 1e-9, mhi + 1e-9)).values)]
    for blab, bm in bounds:
        out.append(f"== {blab}")
        for top in CEIL:
            if top > x.age_gyr.max() + 1e-6:
                continue
            m = bm & (x.age_gyr <= top + 1e-6).values
            out.append(f"   ceiling {top:4.1f}: {post(x[m], K, m0, s0, mu0, top)}")
    g = x[x.source == "grid"].drop_duplicates(["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]).copy()
    if len(g):
        g["L"] = K(g.ks_statistic.values)
        out.append("== profile vs marginal over (mu, E), uniform grid cells, no ceiling, likelihood = null-KDE density")
        for lab, t in (("profile", g.sort_values("L", ascending=False).drop_duplicates(["simulation_id", "age_gyr"])),
                       ("marginal", g.groupby(["simulation_id", "age_gyr"], as_index=False).L.sum())):
            p = t.L.values / t.L.sum(); a = np.sum(p * t.age_gyr.values)
            out.append(f"   {lab:8s}: {a:5.2f} Gyr, weight >= 14.5 Gyr {p[t.age_gyr.values >= 14.5].sum():.0%}")
    txt = "\n".join(out); open(f"{HERE}/bounds_{fit}.txt", "w").write(txt + "\n"); print(txt + "\n")


if __name__ == "__main__":
    for f in sys.argv[1:]:
        scan(f)
