#!/usr/bin/env python3
"""M30 posteriors with an isochrone-independent distance (2026-12-24; user: "what do we need to do to reproduce Martin's
work?" / "2 peaks, one at an extremely old age"). Posterior-only (no new fits): posterior_lit.variant mode "prior" on the
stored refined cells and each fit's own 10,000-draw null, with three priors: the literature prior as run (mu0 14.601 +-
0.085, E68 0.0477 +- 0.011), and the Gaia/Baumgardt & Vasiliev (2021) distance mu0 14.637 +- 0.023 (and +- 0.05) with the
literature E68. Fits: M30_W8 (W ext + age head v8, Ying's Z, MIST, literature grid, 995 sets) and M30_yingiso (Ying's
Zenodo isochrones, same grid). The old peak of M30_W8 sits at mu0 ~14.49, E ~0.003 (strict posterior).
    gaia_prior_m30.py   -> gaia_prior_m30.txt"""
import json, os, sys
import numpy as np, pandas as pd
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; sys.path.insert(0, LF)
import posterior_lit as PL  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
C = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
out = []
for f in ("M30_W8", "M30_yingiso"):
    V = f"{LF}/fits/{f}_refined"; S = json.load(open(f"{V}/posterior_lit/summary.json"))
    x = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=C)
    null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values; m0, s0 = null.mean(), null.std(); K = PL.Kernel(null)
    pr = S["prior"]
    for lab, q in (("literature prior (as run)", pr), ("Gaia mu0 14.637 +- 0.023, lit E", PL.prior_at(pr, centre=14.637, sd_mu0=0.023)),
                   ("Gaia mu0 14.637 +- 0.05, lit E", PL.prior_at(pr, centre=14.637, sd_mu0=0.05))):
        w = PL.variant(x, K, m0, s0, q, mode="prior")
        p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); a = np.sum(p * w.age_gyr); sd = np.sqrt(np.sum(p * (w.age_gyr - a) ** 2))
        mu0 = np.sum(p * (w.distance_modulus - PL.R * w.extinction_ebv)); E = np.sum(p * w.extinction_ebv)
        out.append(f"{f:12s} {lab:34s}: {a:.2f} +- {sd:.2f} Gyr, weight >= 14.5 Gyr {p[w.age_gyr.values >= 14.5].sum():.0%}, "
                   f"mean mu0 {mu0:.3f}, E {E:.3f}, {w.simulation_id.nunique()} sets")
txt = "\n".join(out); open(f"{HERE}/gaia_prior_m30.txt", "w").write(txt + "\n"); print(txt)
