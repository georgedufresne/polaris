#!/usr/bin/env python3
"""Literature-prior posteriors of one refined sCMD fit (lit_fits statistics; STATS.md sect. 2 defines the estimator).

    posterior_lit.py REFINED_DIR FIT [--var VAR_TEMPLATE] [--out OUT_DIR] [--boot B] [--no-plots]
                     [--centre-shift A,B] [--drop-runs RUN[,RUN...]]

--centre-shift A,B   (tests, STATCHECK R4) move the literature prior's centre by A sd(mu0) in implied mu0 and B sd(E68) in
                     E68 for every literature variant (prior, box, ladder bracket, ...); the production rule is unchanged.
--drop-runs RUNS     (tests, STATCHECK R4) remove these runs' rows before anything else (e.g. the mock's truth run).

FIT: a refit of lit_fits/make_lit_setups.py FITS (NGC4147_W, NGC4147_yingiso, NGC5053_W, NGC5466_W, M30_W, M55_W, M55A_W,
M30_yingiso, M55_yingiso) or a production fit (NGC6362_W, 47Tuc_DSEP4, 47Tuc_W, M15_DSEP4, M15_W, M15_yingiso; the
ying8 production dirs also take the refit names). Mock fits use FIT = NGC4147_W. REFINED_DIR is a refined fit dir
(combined_2d_ks_results.csv, bootstrap_2d_ks_results.csv, setup.json); default OUT_DIR = REFINED_DIR/posterior_lit.
Never write into production dirs: give --out (collect_results.py uses lit_fits/production_lit/<FIT>/).

Variants (all use the frozen posterior rule's pieces: null = bootstrap_2d_ks_results.csv, cut = null mean + k sd (ddof 0),
weight = Scott KDE of the null at the KS, (mu, E) profiled per (run, age)):
  prod         the production rule exactly as the production statistics script ran it (posterior.weigh, file row order,
               all rows below the age limits, inside the production box of production dirs; the whole grid of refits);
               checked against REFINED_DIR/<production variant>/posterior_summary.csv (every number, 1e-9)
  oldbox       refits: strict rule restricted to the old production (Ying Table 4) box on the new grid
  box          flat literature box: implied mu0 = mu - 2.68 E within mu0 +- 3 sd and E within E68 +- 3 sd (E >= 0)
  prior        PRIMARY: weight = null KDE(KS) x N(mu - 2.68 E; mu0, sd_mu0) x N(E; E68, sd_E68) (E >= 0), KS <= m0 + 3 s0,
               best cell per (run, age) by that product (S1_scripts/preview.py's prior variant)
  prior_noL / prior_all   prior centred on m_noL / m_all (the Lengen ladder bracket; a common systematic), with the
               CONDITIONAL sd sd_c = sqrt(sd_mu0^2 - ((m_all - m_noL)/2)^2): the adopted sd_mu0 already contains half the
               ladder split in quadrature (lit_boxes/BOXES.md:45), so the bracket must not count it again (STATCHECK R7)
  prior_k2 / prior_k4     cut at m0 + 2 s0 / m0 + 4 s0
  prior_eq     equal weights inside the cut (kernel = 1), x prior
  prior_shift  null shifted so its mean is the best KS (cut = best + 3 s0, kernel shifted)
  prior_dgauss likelihood-like alternative: weight = exp(-(KS - KS_min)^2 / (2 (s0/sqrt2)^2)) x prior, no null cut
               (audit F16's "sd/sqrt2" rule; KS_min = the fit's best KS; cells beyond KS_min + 5 sd/sqrt2 ignored)
  prior_prodcell  production cell (lowest KS) per (run, age), then x prior (cell-choice check)
  prior_sum    (mu, E) marginalised over the SCORED cells (sum of f(KS) x prior per (run, age)) instead of profiled (max)
  prior_sd08   prior with sd(mu0) x 0.8 (prior-width sensitivity)
  prior_allruns   (only if runs outside runs.txt are in the table) the prior variant without the runs.txt filter
For every variant: age mean/sd/median/p16/p84/mode (production histogram bins), rows, runs, n_eff over runs (Kish),
Monte Carlo sd of the mean and of the sd from a bootstrap over runs (all runs of the fit, with replacement; the multinomial
counts are drawn ONCE per run universe and shared by every variant, so variants are paired and "mc_sd_diff_vs_prior" is
the MC sd of (variant mean - prior mean) on the same resamples), weight in the top 1 Gyr of the grid and at each run's age
ceiling (top kept age = min(limit - age step, grid top)), on each grid edge (and whether the edge truncates the variant's
own prior), the weighted implied mu0 and E68 against the prior. Plus: the per-age KS profile (best and median over
runs); the primary's rule half-range (prior/k2/k4/eq/shift) as an explicit uncertainty component; a tolerance curve
(k = 2, 2.5, 3, 3.5, 4); the minimiser-frontier diagnostic of the primary (STATCHECK R8a: share of passing (run, age)
whose product-max cell has an unscored in-grid lattice neighbour with a higher prior); per-run age gaps below the limit.
Outputs (OUT_DIR): summary.json, summary.csv, posterior_summary_<variant>.csv (all parameters, production format),
hist_age.csv (all variants), ks_profile.csv, posterior.png, ks_profile.png."""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P          # noqa: E402

S = "/dartfs-hpc/scratch/f007058/scmd_tb"
E8 = f"{S}/ying8_W14v7"
L = f"{E8}/lit_fits"
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
CORE = f"{E8}/lit_boxes/S1_scripts/boxes_core.json"
BOXES = f"{E8}/lit_boxes/BOXES.json"
R = 2.68                                   # A606 / E68 (lit_boxes L0): implied mu0 = mu606 - R E68
CUT_K = 3.0
BOOT_SEED = 20261211

M15_BINS = {"age": (7.95, 15.15, 0.1), "feh": (-2.605, -1.895, 0.02), "dm": (15.295, 15.615, 0.01),
            "ebv": (-0.0025, 0.1251, 0.005)}                                         # m15f_statistics.py:37-42
# FIT -> spec. prod_dir/prod_variant/prod_box/prod_lim: the production fit and how its posterior was made;
# old_box: the old (Ying Table 4) box on the refit grid; bins "ying8" = ying8_statistics.py:37-41 from setup.json.
SPEC = {
    "NGC4147_W": dict(cluster="NGC4147", var=f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", model="W v1.4",
                      prod_dir=f"{E8}/fits/NGC4147_refined", prod_variant="posterior_strict",
                      prod_lim=f"{E8}/fits/NGC4147/age_limits.json", old_box=((16.2, 16.5), (0.0, 0.03)), bins="ying8"),
    "NGC4147_yingiso": dict(cluster="NGC4147", var=f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", model="Ying's isochrones",
                            prod_dir=f"{E8}/fits/NGC4147_yingiso_refined", prod_variant="posterior_strict",
                            prod_lim=f"{E8}/fits/NGC4147_yingiso/age_limits.json", old_box=((16.2, 16.5), (0.0, 0.03)),
                            bins="ying8"),
    "NGC5053_W": dict(cluster="NGC5053", var=f"{GC}/ngc5053_1000/var/varfeh-225.{{run}}", model="W v1.4",
                      prod_dir=f"{E8}/fits/NGC5053_refined", prod_variant="posterior_strict",
                      prod_lim=f"{E8}/fits/NGC5053/age_limits.json", old_box=((16.1, 16.4), (0.0, 0.03)), bins="ying8"),
    "NGC5466_W": dict(cluster="NGC5466", var=f"{GC}/ngc5466_1000/var/varfeh-200.{{run}}", model="W v1.4",
                      prod_dir=f"{E8}/fits/NGC5466_refined", prod_variant="posterior_strict",
                      prod_lim=f"{E8}/fits/NGC5466/age_limits.json", old_box=((15.95, 16.25), (0.0, 0.03)), bins="ying8"),
    "NGC6362_W": dict(cluster="NGC6362", var=f"{GC}/ngc6362_1000/var/varfeh-108.{{run}}", model="W v1.4",
                      prod_dir=f"{E8}/fits/NGC6362_refined", prod_variant="posterior_strict",
                      prod_lim=f"{E8}/fits/NGC6362/age_limits.json", old_box=((14.4, 14.8), (0.05, 0.10)), bins="ying8"),
    "M30_W": dict(cluster="M30", var=f"{GC}/m30_1000/var/varfeh-231.{{run}}", model="W v1.4",
                  prod_dir=f"{E8}/fits/M30_refined", prod_variant="posterior_strict",
                  prod_lim=f"{E8}/fits/M30/age_limits.json", old_box=((14.6, 14.9), (0.0, 0.10)), bins="ying8"),
    "M55_W": dict(cluster="M55", var=f"{GC}/m55_1000/var/varfeh-190.{{run}}", model="W v1.4",
                  prod_dir=f"{E8}/fits/M55_refined", prod_variant="posterior_strict",
                  prod_lim=f"{E8}/fits/M55/age_limits.json", old_box=((13.8, 14.1), (0.08, 0.15)), bins="ying8"),
    "M55A_W": dict(cluster="M55", var=f"{GC}/m55a_1000/var/varfeh-190.{{run}}", model="W v1.4, [alpha/Fe] N(0.4, 0.1)",
                   prod_dir=f"{E8}/fits/M55_refined", prod_variant="posterior_strict",
                   prod_lim=f"{E8}/fits/M55/age_limits.json", old_box=((13.8, 14.1), (0.08, 0.15)), bins="ying8",
                   prod_note="production M55 W has the old [alpha/Fe] N(0.2, 0.1) sets"),
    "M30_yingiso": dict(cluster="M30", var=f"{GC}/m30_1000/var/varfeh-231.{{run}}", model="Ying's isochrones",
                        prod_dir=None, old_box=((14.6, 14.9), (0.0, 0.10)), bins="ying8"),
    "M55_yingiso": dict(cluster="M55", var=f"{GC}/m55_1000/var/varfeh-190.{{run}}", model="Ying's isochrones",
                        prod_dir=None, old_box=((13.8, 14.1), (0.08, 0.15)), bins="ying8"),
    # 2026-12-14 (main session): Ying-iso refits of NGC 5053 and NGC 5466 (one-change pairs; no production fit)
    "NGC5053_yingiso": dict(cluster="NGC5053", var=f"{GC}/ngc5053_1000/var/varfeh-225.{{run}}", model="Ying's isochrones",
                            prod_dir=None, old_box=((16.1, 16.4), (0.0, 0.03)), bins="ying8"),
    "NGC5466_yingiso": dict(cluster="NGC5466", var=f"{GC}/ngc5466_1000/var/varfeh-200.{{run}}", model="Ying's isochrones",
                            prod_dir=None, old_box=((15.95, 16.25), (0.0, 0.03)), bins="ying8"),
    # 2026-12-14: DSEP4 Monte Carlo-on refits of the same var sets as the W fits (d4mc)
    "M30_D4": dict(cluster="M30", var=f"{GC}/m30_1000/var/varfeh-231.{{run}}", model="DSEP4, Monte Carlo on",
                   prod_dir=None, old_box=((14.6, 14.9), (0.0, 0.10)), bins="ying8"),
    "M55A_D4": dict(cluster="M55", var=f"{GC}/m55a_1000/var/varfeh-190.{{run}}",
                    model="DSEP4, Monte Carlo on, [alpha/Fe] N(0.4, 0.1)", prod_dir=None,
                    old_box=((13.8, 14.1), (0.08, 0.15)), bins="ying8"),
    "NGC4147_D4": dict(cluster="NGC4147", var=f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", model="DSEP4, Monte Carlo on",
                       prod_dir=None, old_box=((16.2, 16.5), (0.0, 0.03)), bins="ying8"),
    "NGC5466_D4": dict(cluster="NGC5466", var=f"{GC}/ngc5466_1000/var/varfeh-200.{{run}}", model="DSEP4, Monte Carlo on",
                       prod_dir=None, old_box=((15.95, 16.25), (0.0, 0.03)), bins="ying8"),
    "M15_DSEP4": dict(cluster="M15", var="/dartfs-hpc/scratch/f007058/M15/dsep4/var/varfeh-227.{run}",
                      model="DSEP4, Monte Carlo on", prod_dir=f"{S}/m15_final_mc_refined",
                      prod_variant="posterior_strict_yingbox", prod_box=((15.3, 15.6), (0.08, 0.12)),
                      prod_lim=f"{S}/m15_final_mc/m15_age_limits_d4mc.json", old_box=((15.3, 15.6), (0.08, 0.12)),
                      bins=M15_BINS),
    "M15_W": dict(cluster="M15", var=f"{GC}/m15_1000/var/varfeh-227.{{run}}", model="W v1.4",
                  prod_dir=f"{S}/m15_final_W14v7_1000_refined", prod_variant="posterior_strict_yingbox",
                  prod_box=((15.3, 15.6), (0.08, 0.12)), prod_lim=f"{S}/m15_final_W14v7_1000/m15_age_limits.json",
                  old_box=((15.3, 15.6), (0.08, 0.12)),
                  bins=dict(M15_BINS, age=(9.95, 16.15, 0.1), dm=(15.145, 15.615, 0.01))),   # m15f_statistics_1000.py:39
    "M15_yingiso": dict(cluster="M15", var="/dartfs-hpc/scratch/f007058/M15/dsep4/var/varfeh-227.{run}",
                        model="Ying's isochrones", prod_dir=f"{S}/m15_final_yingiso_refined",
                        prod_variant="posterior_strict", prod_box=None,
                        prod_lim="/dartfs-hpc/scratch/f007058/M15/iso_ying2025/age_limits_ying.json",
                        old_box=((15.3, 15.6), (0.0, 0.12)),
                        bins=dict(M15_BINS, age=(7.9, 16.15, 0.2), ebv=(-0.0025, 0.1551, 0.005))),  # m15yi_statistics.py:39
    "47Tuc_DSEP4": dict(cluster="47Tuc", var=f"{S}/tuc_d4v2_build/var/varfeh-077.{{run}}", model="DSEP4, Monte Carlo on",
                        prod_dir=f"{S}/tuc_final_mc_refined", prod_variant="posterior_strict_D17",
                        prod_box=((13.15, 13.45), (0.0, 0.05)), prod_lim=f"{S}/tuc_final_mc/tuc_age_limits_d4mc.json",
                        old_box=((13.15, 13.45), (0.0, 0.05)), bins={"dm": (13.145, 13.565, 0.01)}),  # tucf_statistics.py:35
    "47Tuc_W": dict(cluster="47Tuc", var=f"{S}/tuc_d4v2_build/var/varfeh-077.{{run}}", model="W v1.4",
                    prod_dir=f"{S}/tuc_final_W14v7_refined", prod_variant="posterior_strict_D17",
                    prod_box=((13.15, 13.45), (0.0, 0.05)), prod_lim=f"{S}/tuc_final_W14v7/tuc_age_limits_W14v7.json",
                    old_box=((13.15, 13.45), (0.0, 0.05)), bins={"dm": (13.145, 13.565, 0.01)}),
}
COLS = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]


# ----------------------------------------------------------------------------------------------- inputs
def prior_of(cluster):
    """Literature prior and box of a cluster: full-precision values from boxes_core.json (the source of BOXES.json),
    checked against BOXES.json's rounded entries."""
    c = json.load(open(CORE))[cluster]
    b = {x["cluster"]: x for x in json.load(open(BOXES))["boxes"]}[cluster]
    for k1, k2, tol in (("mu0", "mu0", 6e-4), ("mu0_sd", "mu0_sd", 6e-4), ("E68", "E68_center", 6e-5),
                        ("E68_sd", "E68_sd", 6e-5), ("m_noL", "m_noLengen", 6e-4), ("m_all", "m_all", 6e-4)):
        assert abs(c[k1] - b[k2]) < tol, (cluster, k1, c[k1], b[k2])
    return dict(mu0=c["mu0"], mu0_sd=c["mu0_sd"], E68=c["E68"], E68_sd=c["E68_sd"], m_noL=c["m_noL"], m_all=c["m_all"],
                mu606=c["mu606"], mu606_sd=c["mu606_sd"], box_mu0=list(c["box_mu0"]), box_E68=list(c["box_E68"]))


# 2026-12-14: V&C colour refits (VandenBerg & Clem 2003 + Sirianni 2005; make_lit_setups.py *_WVC / *_D4VC): same spec
# as the MIST base fit, with the colour transformation in the model label
SPEC["M30_WYM"] = dict(SPEC["M30_W"], var=f"{L}/compare/ymatch/var_wym/varfeh-231.{{run}}",
                      model="W v1.4, Ying-matched (his Z, alexcoef 1.0), V&C colours")
SPEC["M30_D4F"] = dict(SPEC["M30_W"], var=f"{L}/compare/ymatch/var_d4f/varfeh-231.{{run}}",
                      model="DSEP4 Monte Carlo on, fine masses, his Z, alexcoef/opalcoef2/cocoef 1.0, V&C colours")
# 2026-12-19: the W ext + age head v8 refits of all clusters (make_lit_setups.py *_W8): the MIST W spec with no
# production dir (the v7 production fit is not this model); M15 ages 8-17
for _b, _n in (("M30_W", "M30_W8"), ("M15_W", "M15_W8"), ("M55A_W", "M55A_W8"), ("NGC4147_W", "NGC4147_W8"),
               ("NGC5053_W", "NGC5053_W8"), ("NGC5466_W", "NGC5466_W8"), ("NGC6362_W", "NGC6362_W8"), ("47Tuc_W", "47Tuc_W8")):
    SPEC[_n] = dict(SPEC[_b], model=SPEC[_b]["model"].replace("W v1.4", "W ext + age head v8") + ("" if _n == "47Tuc_W8" else ", Ying's Z"),
                    prod_dir=None, prod_variant="posterior_strict", prod_box=None)
SPEC["M15_W8"]["bins"] = dict(SPEC["M15_W"]["bins"], age=(7.95, 17.15, 0.1))
# 2026-12-19: the CONF1DENCE-H test (make_lit_setups.py M30_H8S / M30_W8S / M30_H8)
SPEC["M30_H8S"] = dict(SPEC["M30_W"], model="H v1.4 + age head v8 (32-draw median), Ying's Z, V&C colours, Ying's box", prod_dir=None)
SPEC["M30_W8S"] = dict(SPEC["M30_W"], model="W ext + age head v8, Ying's Z, V&C colours, Ying's box", prod_dir=None)
# 2026-12-25: M30_VCBOX = M30_W8S on all 1000 sets with his ages (8.0-16.0); make_lit_setups.py M30_VCBOX
SPEC["M30_VCBOX"] = dict(SPEC["M30_W"], model="W ext + age head v8, Ying's Z, V&C colours, Ying's box and ages, 1000 sets", prod_dir=None)
SPEC["M30_VCBOX99"] = dict(SPEC["M30_VCBOX"], model=SPEC["M30_VCBOX"]["model"] + ", KS at the 99th percentile (Martin's)")
# 2026-12-26: NGC5053_VCBOX99 = M30_VCBOX99's recipe for NGC 5053 (his box, ages, V&C colours, KS 99th, binary 0.073, PDMF -1.26)
SPEC["NGC5053_VCBOX99"] = dict(SPEC["NGC5053_W"], model="W ext + age head v8, Ying's Z, V&C colours, Ying's box and ages, 1000 sets, "
                               "KS at the 99th percentile (Martin's)", prod_dir=None)
# 2026-12-27: the same recipe on M15, M55 (M55A sets) and NGC 4147 (make_lit_setups.py *_VCBOX99; binary/PDMF from the cited papers)
for _b, _n in (("M15_W", "M15_VCBOX99"), ("M55A_W", "M55A_VCBOX99"), ("NGC4147_W", "NGC4147_VCBOX99")):
    SPEC[_n] = dict(SPEC[_b], model="W ext + age head v8, Ying's Z, V&C colours, Ying's box and ages, 1000 sets, "
                    "KS at the 99th percentile (Martin's)", prod_dir=None, prod_variant="posterior_strict", prod_box=None)
SPEC["M15_VCBOX99"]["old_box"] = ((15.3, 15.6), (0.08, 0.15))          # his global_var.py / outchi2_2dks_rerun range
SPEC["M15_VCBOX99"]["bins"] = dict(M15_BINS, age=(7.95, 16.15, 0.1), dm=(15.295, 15.615, 0.01), ebv=(0.0775, 0.1551, 0.005))
SPEC["M30_H8"] = dict(SPEC["M30_W"], model="H v1.4 + age head v8 (32-draw median), Ying's Z", prod_dir=None)
SPEC["M30_W8B"] = dict(SPEC["M30_W"], model="W v1.4 interim + age head v7 (production), V&C colours, Ying's box")
SPEC["M30_W8H"] = dict(SPEC["M30_W"], model="W v1.4 interim + age head v8, V&C colours, Ying's box")
SPEC["M30_W8E"] = dict(SPEC["M30_W"], model="W ext (5fc61d1) + age head v8, V&C colours, Ying's box")
for _b, _n in (("NGC4147_W", "NGC4147_WVC"), ("NGC5053_W", "NGC5053_WVC"), ("NGC5466_W", "NGC5466_WVC"),
               ("NGC6362_W", "NGC6362_WVC"), ("M30_W", "M30_WVC"), ("M55A_W", "M55A_WVC"), ("M30_D4", "M30_D4VC"),
               ("M55A_D4", "M55A_D4VC"), ("NGC4147_D4", "NGC4147_D4VC"), ("NGC5466_D4", "NGC5466_D4VC"),
               ("M15_W", "M15_WVC"), ("M15_DSEP4", "M15_D4VC"), ("47Tuc_W", "47Tuc_WVC"), ("47Tuc_DSEP4", "47Tuc_D4VC")):
    SPEC[_n] = dict(SPEC[_b], model=SPEC[_b]["model"] + ", V&C colours")


def bins_of(spec, setup, mc):
    """Histogram bins exactly as the fit's production statistics script built them."""
    bins = P.BINS["47tuc"]()
    if spec["bins"] == "ying8":                                  # ying8_statistics.py:31-41
        feh0 = mc.FeH.mean() if "FeH" in mc else -2.0
        (d0, d1, _), (e0, e1, _) = setup["dm_grid"], setup["ebv_grid"]
        new = {"age": (7.95, 17.15, 0.1), "feh": (round(feh0 - 0.605, 3), round(feh0 + 0.615, 3), 0.02),
               "dm": (d0 - 0.005, d1 + 0.01, 0.01), "ebv": (e0 - 0.0025, e1 + 0.0026, 0.005)}
    else:
        new = spec["bins"]
    for k, (a, b, st) in new.items():
        e = np.arange(a, b, st)
        bins[k] = {"edges": e, "centers": (e[:-1] + e[1:]) / 2}
    return bins


def nodes(grid):
    v = np.arange(*grid)
    return float(v[0]), float(v[-1])


class Kernel:
    """The null's Scott KDE (posterior.weigh's), tabulated on a fine grid (relative interpolation error ~1e-6;
    the exact reproduction of production uses posterior.weigh itself)."""

    def __init__(self, boot):
        self.kde = gaussian_kde(boot, bw_method="scott")
        lo, hi = boot.min() - 12 * self.kde.factor * boot.std(), boot.max() + 12 * self.kde.factor * boot.std()
        self.x = np.linspace(min(lo, 0.0), hi, 40001)
        self.y = self.kde(self.x)

    def __call__(self, ks, shift=0.0):
        return np.interp(np.asarray(ks, float) - shift, self.x, self.y, left=0.0, right=0.0)


def prior_at(pr, centre=None, sd_mu0=None):
    """The prior dict with another implied-mu0 centre and/or sd (mu606 marginal kept consistent: mu606 = mu0 + R E68,
    sd(mu606) = hypot(sd_mu0, R sd_E68), as boxes_core.json builds them)."""
    q = dict(pr)
    if centre is not None:
        q["mu0"] = float(centre)
    if sd_mu0 is not None:
        q["mu0_sd"] = float(sd_mu0)
    q["mu606"] = q["mu0"] + R * q["E68"]
    q["mu606_sd"] = float(np.hypot(q["mu0_sd"], R * q["E68_sd"]))
    return q


def shifted_prior(pr, a, b):
    """--centre-shift: centre moved by a sd(mu0) in implied mu0 and b sd(E68) in E68 (ladder ends and flat box move along)."""
    q = dict(pr)
    dmu, de = a * pr["mu0_sd"], b * pr["E68_sd"]
    q.update(mu0=pr["mu0"] + dmu, E68=pr["E68"] + de, m_noL=pr["m_noL"] + dmu, m_all=pr["m_all"] + dmu,
             box_mu0=[x + dmu for x in pr["box_mu0"]], box_E68=[max(0.0, x + de) for x in pr["box_E68"]])
    return prior_at(q)


def ladder_sd(pr):
    """Conditional-on-ladder sd of mu0 (STATCHECK R7): the adopted sd minus half the m_all - m_noL split in quadrature."""
    return float(np.sqrt(max(pr["mu0_sd"] ** 2 - ((pr["m_all"] - pr["m_noL"]) / 2) ** 2, 1e-12)))


def gprior(mu, e, pr, centre=None):
    """N(mu - R E; centre, sd_mu0) x N(E; E68, sd_E68), zero for E < 0 (truncation at E68 = 0)."""
    c = pr["mu0"] if centre is None else centre
    g = np.exp(-0.5 * (((mu - R * e) - c) / pr["mu0_sd"]) ** 2) * np.exp(-0.5 * ((e - pr["E68"]) / pr["E68_sd"]) ** 2)
    return np.where(e >= -1e-9, g, 0.0)


# ----------------------------------------------------------------------------------------------- the rule
def select(df, score, best_by="score"):
    """Per (run, age) the row with the highest score (best_by='score') or the lowest KS ('ks'); deterministic
    tie-break on (KS, mu, E), so row order and duplicate rows cannot change the result."""
    d = df.assign(_s=score)
    d = d[d._s > 0]
    if d.empty:
        return d
    if best_by == "score":
        d = d.sort_values(["simulation_id", "age_gyr", "_s", "ks_statistic", "distance_modulus", "extinction_ebv"],
                          ascending=[True, True, False, True, True, True], kind="mergesort")
    else:
        d = d.sort_values(["simulation_id", "age_gyr", "ks_statistic", "distance_modulus", "extinction_ebv"],
                          kind="mergesort")
    d = d.drop_duplicates(["simulation_id", "age_gyr"], keep="first")
    return d


def variant(rows, kern, m0, s0, pr, k=CUT_K, mode="prior", centre=None, shift=0.0, mask=None):
    """Weighted (run, age) table of one variant, with P_KS_normalized (production column name)."""
    d = rows if mask is None else rows[mask]
    cut = m0 + shift + k * s0
    if mode != "dgauss":
        d = d[d.ks_statistic <= cut]
    if d.empty:
        return d.assign(P_KS_normalized=[])
    dens = kern(d.ks_statistic.values, shift)
    if mode == "flat":                                    # strict rule (box / oldbox): lowest KS, null-KDE weight
        w = select(d, dens, best_by="ks")
        w = w.assign(_w=w._s)
    elif mode == "prior":
        w = select(d, dens * gprior(d.distance_modulus.values, d.extinction_ebv.values, pr, centre))
        w = w.assign(_w=w._s)
    elif mode == "eq":
        w = select(d, (dens > -1) * gprior(d.distance_modulus.values, d.extinction_ebv.values, pr, centre))
        w = w.assign(_w=w._s)
    elif mode == "dgauss":                                # likelihood-like: Gaussian in KS - KS_min, sd s0/sqrt2 (F16)
        sig = s0 / np.sqrt(2.0)
        d = d[d.ks_statistic <= shift + 5 * sig] if shift else d
        w = select(d, np.exp(-0.5 * ((d.ks_statistic.values - shift) / sig) ** 2)
                   * gprior(d.distance_modulus.values, d.extinction_ebv.values, pr, centre))
        w = w.assign(_w=w._s)
    elif mode == "prodcell":
        w = select(d, dens, best_by="ks")
        w = w.assign(_w=w._s * gprior(w.distance_modulus.values, w.extinction_ebv.values, pr, centre))
        w = w[w._w > 0]
    elif mode == "sum":                                   # (mu, E) summed over the scored passing cells (O3)
        sc = dens * gprior(d.distance_modulus.values, d.extinction_ebv.values, pr, centre)
        # one term per CELL (duplicate rows of a cell, e.g. from a refinement merge, count once: the highest score),
        # summed in a canonical order so row order cannot change the result
        u = d.assign(_t=sc, _m=np.round(d.distance_modulus.values, 4), _e=np.round(d.extinction_ebv.values, 5))
        u = u.sort_values(["simulation_id", "age_gyr", "_m", "_e", "_t"], ascending=[True, True, True, True, False],
                          kind="mergesort").drop_duplicates(["simulation_id", "age_gyr", "_m", "_e"], keep="first")
        tot_ra = u.groupby(["simulation_id", "age_gyr"], sort=True)._t.sum()
        w = select(d, sc)                                 # the product-max cell represents (mu, E) of the pair
        w = w.assign(_w=tot_ra.reindex(pd.MultiIndex.from_arrays([w.simulation_id, w.age_gyr])).values)
    tot = w._w.sum()
    return w.assign(P_KS_normalized=w._w / tot if tot > 0 else np.nan).drop(columns=["_s", "_w"])


# ----------------------------------------------------------------------------------------------- summaries
class BootCounts:
    """Multinomial bootstrap counts over runs, drawn ONCE per run universe from a fresh rng(BOOT_SEED) and shared by
    every variant on that universe (STATCHECK R2): variants are paired, and no MC number depends on the variant list."""

    def __init__(self, nboot):
        self.nboot, self.cache = nboot, {}

    def __call__(self, universe):
        key = tuple(int(x) for x in universe)
        if key not in self.cache:
            n = len(key)
            self.cache[key] = np.random.default_rng(BOOT_SEED).multinomial(n, np.full(n, 1.0 / n),
                                                                           size=self.nboot).astype(float)
        return self.cache[key]


def age_step(setup):
    return float(np.round(np.min(np.diff(sorted(setup["ages"]))), 3))


def describe(w, runs_all, mc, bins, lim, grid, pr, counts, tmax, step):
    """Statistics + diagnostics of one weighted table. Returns (stats, posteriors, bootstrap means per resample)."""
    if w is None or w.empty or not np.isfinite(w.P_KS_normalized).all():
        return None, None, None
    post = P.posteriors(w, mc, bins)
    st = post["age"][2]
    p = w.P_KS_normalized.values
    a, mu, e = w.age_gyr.values, w.distance_modulus.values, w.extinction_ebv.values
    m0v = mu - R * e
    # per-run aggregates over ALL runs of the fit (zero for runs without weight): bootstrap over runs
    idx = pd.Index(runs_all)
    Wr = pd.Series(p, index=w.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
    Ar = pd.Series(p * a, index=w.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
    A2 = pd.Series(p * a * a, index=w.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
    n = len(idx)
    cnt = counts(runs_all)
    sw = cnt @ Wr
    ok = sw > 0
    bm_all = np.full(len(sw), np.nan)
    bm_all[ok] = (cnt @ Ar)[ok] / sw[ok]
    bm = bm_all[ok]
    bs = np.sqrt(np.maximum((cnt @ A2)[ok] / sw[ok] - bm ** 2, 0))
    n_eff = Wr.sum() ** 2 / np.sum(Wr ** 2)
    (gm0, gm1), (ge0, ge1) = grid
    edge = {"mu_bottom": np.abs(mu - gm0) < 0.005, "mu_top": np.abs(mu - gm1) < 0.005,
            "E_bottom": np.abs(e - ge0) < 0.0005, "E_top": np.abs(e - ge1) < 0.0005}
    # an edge truncates if the literature prior has > 1 % of its mass beyond it (E = 0 is a physical bound)
    from scipy.stats import norm
    beyond = {"mu_bottom": norm.cdf((gm0 - pr["mu606"]) / pr["mu606_sd"]),
              "mu_top": norm.sf((gm1 - pr["mu606"]) / pr["mu606_sd"]),
              "E_bottom": 0.0 if ge0 <= 1e-9 else norm.cdf((ge0 - pr["E68"]) / pr["E68_sd"]),
              "E_top": norm.sf((ge1 - pr["E68"]) / pr["E68_sd"])}
    ew = {k: float(p[v].sum()) for k, v in edge.items()}
    trunc = float(sum(ew[k] for k in ew if beyond[k] > 0.01))
    # top kept age of each run = min(limit - age step, grid top) (STATCHECK R1: 0.2-Gyr grids, limits above the grid)
    ceil = a >= np.minimum(w.simulation_id.map(lim).values - step, tmax) - 1e-6
    top1 = a > tmax - 1.0 + 1e-6
    m_mu0, m_e = float(np.sum(p * m0v)), float(np.sum(p * e))
    out = dict(age_mean=float(st["mean"]), age_sd=float(st["std"]), age_median=float(st["median"]),
               age_p16=float(st["p16"]), age_p84=float(st["p84"]), age_mode=float(st["mode"]),
               age_mean_direct=float(np.sum(p * a)), rows=int(len(w)), runs=int((Wr > 0).sum()), runs_total=int(n),
               n_eff=float(n_eff), mc_sd_mean=float(bm.std()), mc_sd_sd=float(bs.std()),
               mc_p16_mean=float(np.percentile(bm, 16)), mc_p84_mean=float(np.percentile(bm, 84)),
               top_run_share=float(np.sort(Wr)[::-1][:1].sum() / Wr.sum()),
               top5_run_share=float(np.sort(Wr)[::-1][:5].sum() / Wr.sum()),
               top1gyr=float(p[top1].sum()), age_ceiling=float(p[ceil].sum()),
               edges=ew, edge_prior_mass_beyond={k: float(v) for k, v in beyond.items()}, truncating=trunc,
               mu_mean=float(np.sum(p * mu)), E_mean=m_e, mu0_mean=m_mu0,
               mu0_sd=float(np.sqrt(np.sum(p * (m0v - m_mu0) ** 2))), E_sd=float(np.sqrt(np.sum(p * (e - m_e) ** 2))),
               z_mu0=float((m_mu0 - pr["mu0"]) / pr["mu0_sd"]), z_E=float((m_e - pr["E68"]) / pr["E68_sd"]),
               min_ks=float(w.ks_statistic.min()))
    out["flag"] = ("*" if trunc >= 0.02 else "") + ("‡" if out["age_ceiling"] >= 0.05 else "")   # S1/BOXES flags
    out["prior_centre_mu0"], out["prior_sd_mu0"] = float(pr["mu0"]), float(pr["mu0_sd"])
    return out, post, bm_all


def frontier(w, scored_rows, pr, grid, steps, flags=False):
    """STATCHECK R8a: for each weighted (run, age) of a prior variant, does its chosen (product-max) cell have an UNSCORED
    in-grid lattice neighbour (mu +- dm step, E +- dE step) with a higher prior? (statcheck/frontier.py, vectorised.)
    Such pairs stop where the KS-only descent stopped, before the f(KS) x prior compromise cell."""
    (gm0, gm1), (ge0, ge1) = grid
    dm, de = steps
    if w is None or w.empty:
        return None
    im = lambda x: np.round((np.asarray(x) - gm0) / dm).astype(np.int64)
    ie = lambda x: np.round((np.asarray(x) - ge0) / de).astype(np.int64)
    it = lambda x: np.round(np.asarray(x) * 100).astype(np.int64)
    nm, ne = int(round((gm1 - gm0) / dm)), int(round((ge1 - ge0) / de))
    key = lambda r, t, m, e: ((np.asarray(r, np.int64) * 10000 + t) * 100000 + m) * 100000 + e
    scored = set(key(scored_rows.simulation_id.values, it(scored_rows.age_gyr.values), im(scored_rows.distance_modulus.values),
                     ie(scored_rows.extinction_ebv.values)).tolist())
    r, t = w.simulation_id.values, it(w.age_gyr.values)
    m, e = im(w.distance_modulus.values), ie(w.extinction_ebv.values)
    p0 = gprior(w.distance_modulus.values, w.extinction_ebv.values, pr)
    gain = np.ones(len(w))
    for a in (-1, 0, 1):
        for c in (-1, 0, 1):
            if a == 0 and c == 0:
                continue
            mm, ee = m + a, e + c
            ok = (mm >= 0) & (mm <= nm) & (ee >= 0) & (ee <= ne)
            uns = np.array([k not in scored for k in key(r, t, mm, ee).tolist()]) & ok
            g = np.where(p0 > 0, gprior(gm0 + mm * dm, ge0 + ee * de, pr) / np.where(p0 > 0, p0, 1.0), 1.0)
            gain = np.where(uns & (g > gain), g, gain)
    fr = gain > 1.0 + 1e-12
    if flags:                                             # per-pair flags (statfix/ascent uses them)
        return fr, gain
    p = w.P_KS_normalized.values
    a_ = w.age_gyr.values
    out = dict(pairs=int(len(w)), frontier_pairs=int(fr.sum()), frontier_fraction=float(fr.mean()),
               frontier_weight=float(p[fr].sum()), steps=[float(dm), float(de)])
    if fr.any():
        out.update(gain_p50=float(np.percentile(gain[fr], 50)), gain_p90=float(np.percentile(gain[fr], 90)),
                   gain_max=float(gain[fr].max()), age_frontier=float(np.sum(p[fr] * a_[fr]) / p[fr].sum()))
    if (~fr).any():
        out["age_rest"] = float(np.sum(p[~fr] * a_[~fr]) / p[~fr].sum())
    # one-step bound (INFERRED, not a rescoring): the mean if every frontier pair's weight rose by its neighbour's prior gain
    # with an unchanged KS (an upper bound on one lattice step; R8b measures the real effect)
    p1 = np.where(fr, p * gain, p)
    out["age_mean_one_step_bound"] = float(np.sum(p1 * a_) / p1.sum())
    out["age_mean"] = float(np.sum(p * a_))
    return out


def tolerance_curve(rows, kern, m0, s0, pr, runs_u, counts, ks=(2.0, 2.5, 3.0, 3.5, 4.0)):
    """STATCHECK O7: the primary vs the cut k (direct weighted mean/sd, n_eff, MC on the shared run resamples)."""
    res = {}
    cnt = counts(runs_u)
    idx = pd.Index(runs_u)
    for k in ks:
        w = variant(rows, kern, m0, s0, pr, k=k, mode="prior")
        if w.empty:
            res[f"{k:g}"] = None
            continue
        p, a = w.P_KS_normalized.values, w.age_gyr.values
        Wr = pd.Series(p, index=w.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
        Ar = pd.Series(p * a, index=w.simulation_id.values).groupby(level=0).sum().reindex(idx, fill_value=0.0).values
        sw = cnt @ Wr
        ok = sw > 0
        m = float(np.sum(p * a))
        res[f"{k:g}"] = dict(age_mean=m, age_sd=float(np.sqrt(np.sum(p * (a - m) ** 2))),
                             n_eff=float(Wr.sum() ** 2 / np.sum(Wr ** 2)), runs=int((Wr > 0).sum()),
                             mc_sd_mean=float(((cnt @ Ar)[ok] / sw[ok]).std()), rows=int(len(w)))
    return res


def ks_profile(rows, m0, s0):
    b = rows.groupby(["age_gyr", "simulation_id"]).ks_statistic.min().reset_index()
    g = b.groupby("age_gyr").ks_statistic
    prof = pd.DataFrame({"best_ks": g.min(), "median_ks": g.median(), "runs": g.size()}).reset_index()
    prof["best_z"] = (prof.best_ks - m0) / s0
    prof["median_z"] = (prof.median_ks - m0) / s0
    return prof


# ----------------------------------------------------------------------------------------------- plots
INK, MUTED, RULE = "#191919", "#666666", "#d9d8d4"
C1, C2, C3 = "#257de0", "#f47230", "#00b894"               # dataviz reference palette, slots 1-3


def plots(out, fit, hists, res, prof, m0, s0, prior):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    show = [("prod", "production rule" if res.get("oldbox") is None else "strict, whole new grid", "#9c9c9c", "-"),
            ("oldbox", "strict, old box", MUTED, ":"), ("box", "flat literature box", C2, "-"),
            ("prior", "literature prior (primary)", C1, "-")]
    for key, lab, col, ls in show:
        if key in hists and res.get(key):
            c, h = hists[key]
            ax.step(c, h, where="mid", color=col, lw=2.0 if key == "prior" else 1.4, ls=ls,
                    label=f"{lab}: {res[key]['age_mean']:.2f} ± {res[key]['age_sd']:.2f}")
    if res.get("prior_noL") and res.get("prior_all"):
        for key in ("prior_noL", "prior_all"):
            ax.axvline(res[key]["age_mean"], color=C1, lw=0.9, ls="--")
        ax.plot([], [], color=C1, lw=0.9, ls="--", label=f"prior mean with centre m_noL / m_all: "
                f"{res['prior_noL']['age_mean']:.2f} / {res['prior_all']['age_mean']:.2f}")
    ax.set_xlabel("age (Gyr)")
    ax.set_ylabel("posterior probability per age node")
    ax.set_title(f"{fit}: age posteriors (prior mu0 {prior['mu0']:.3f} ± {prior['mu0_sd']:.3f}, "
                 f"E68 {prior['E68']:.4f} ± {prior['E68_sd']:.4f})", fontsize=10, color=INK, loc="left")
    fig.legend(frameon=False, fontsize=8.5, loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    fig.savefig(f"{out}/posterior.png", dpi=140)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(8.2, 4.0))
    ax.plot(prof.age_gyr, prof.best_z, color=C1, lw=2, label="best over runs")
    ax.plot(prof.age_gyr, prof.median_z, color=C2, lw=2, label="median over runs")
    for k, ls in ((2, ":"), (3, "-"), (4, ":")):
        ax.axhline(k, color=MUTED, lw=1 if k == 3 else 0.8, ls=ls, label="cut k = 3 (k = 2, 4 dotted)" if k == 3 else None)
    ax.axhline(0, color=RULE, lw=0.8)
    lo = min(-1.5, float(prof.best_z.min()) - 0.5)
    ax.set_ylim(lo, max(8.0, min(float(prof.best_z.max()) + 2, 15.0)))
    ax.set_xlabel("age (Gyr)")
    ax.set_ylabel("(min KS of a (run, age) - null mean) / null sd")
    ax.set_title(f"{fit}: per-age KS profile (null mean {m0:.5f}, sd {s0:.5f})", fontsize=10, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{out}/ks_profile.png", dpi=140)
    plt.close(fig)


# ----------------------------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("refined_dir")
    ap.add_argument("fit", choices=sorted(SPEC))
    ap.add_argument("--var", help="var-file template with {run} (default: the FIT's)")
    ap.add_argument("--out", help="output dir (default REFINED_DIR/posterior_lit)")
    ap.add_argument("--boot", type=int, default=2000, help="bootstrap replicates over runs")
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument("--rows", help=argparse.SUPPRESS)              # tests: a CSV of rows instead of the fit's table
    ap.add_argument("--centre-shift", help="A,B: prior centre moved by A sd(mu0) and B sd(E68) (tests; STATCHECK R4)")
    ap.add_argument("--drop-runs", help="RUN[,RUN...]: runs removed before anything else (tests; STATCHECK R4)")
    a = ap.parse_args(argv)
    t0 = time.time()
    G = os.path.abspath(a.refined_dir.rstrip("/"))
    spec = SPEC[a.fit]
    out = os.path.abspath(a.out or f"{G}/posterior_lit")
    is_prod = spec.get("prod_dir") is not None and os.path.realpath(G) == os.path.realpath(spec["prod_dir"])
    if is_prod and os.path.realpath(out).startswith(os.path.realpath(G) + "/"):
        sys.exit(f"{G} is a production fit: give --out outside it (lit_fits/production_lit/{a.fit})")
    os.makedirs(out, exist_ok=True)
    setup = json.load(open(f"{G}/setup.json"))
    pr = prior_of(spec["cluster"])
    shift_ab = None
    if a.centre_shift:
        shift_ab = [float(x) for x in a.centre_shift.split(",")]
        pr = shifted_prior(pr, *shift_ab)
    drop = sorted(int(x) for x in a.drop_runs.split(",")) if a.drop_runs else []
    lim_file = spec["prod_lim"] if is_prod else f"{G}/age_limits.json"
    if not os.path.exists(lim_file):
        lim_file = os.environ.get("TUC_AGE_LIMITS", lim_file)
    lim = {int(k): v for k, v in json.load(open(lim_file)).items()}
    var = a.var or spec["var"]
    raw = pd.read_csv(a.rows or f"{G}/combined_2d_ks_results.csv", usecols=COLS)
    if drop:
        raw = raw[~raw.simulation_id.isin(drop)]
    n_raw = len(raw)
    rows = raw[raw.age_gyr < raw.simulation_id.map(lim) - 1e-6]            # NaN limit (run unknown) -> dropped
    boot = pd.read_csv(f"{G}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
    m0, s0 = float(boot.mean()), float(boot.std())
    kern = Kernel(boot)
    mc = P.read_mc_inputs(var, sorted(rows.simulation_id.unique()))
    bins = bins_of(spec, setup, mc)
    counts = BootCounts(a.boot)
    tmax = float(max(setup["ages"]))
    step = age_step(setup)
    res, hists, tables = {}, {}, {}
    info = dict(fit=a.fit, cluster=spec["cluster"], model=spec["model"], refined_dir=G, out_dir=out,
                production_dir=spec.get("prod_dir"), is_production_dir=bool(is_prod), var=var, age_limits=lim_file,
                null=dict(n=int(len(boot)), mean=m0, sd=s0, cut3=m0 + 3 * s0,
                          cell=json.load(open(f"{G}/bootstrap/cell.json")) if os.path.exists(f"{G}/bootstrap/cell.json") else None),
                prior=pr, R=R, rows_in_table=int(n_raw), rows_below_age_limits=int(len(rows)),
                centre_shift_sd=shift_ab, dropped_runs=drop, age_step=step, grid_top_age=tmax)

    # (a) production rule, exactly as production (file row order, posterior.weigh)
    pv = spec.get("prod_variant", "posterior_strict") if is_prod else "posterior_strict"
    box = spec.get("prod_box") if is_prod else None
    prow = rows
    if box:
        (b0, b1), (e0, e1) = box
        prow = rows[(rows.extinction_ebv >= e0 - 1e-9) & (rows.extinction_ebv <= e1 + 1e-9)
                    & (rows.distance_modulus >= b0 - 1e-9) & (rows.distance_modulus <= b1 + 1e-9)]
    wprod = P.weigh(prow, boot, m0 + 3 * s0)
    dm_grid, ebv_grid = setup["dm_grid"], setup["ebv_grid"]
    grid = (nodes(dm_grid), nodes(ebv_grid))
    runs_file = f"{G}/runs.txt"
    runs_all = sorted(rows.simulation_id.unique())
    st, post, bms = describe(wprod, runs_all, mc, bins, lim, grid, pr, counts, tmax, step)
    boot_means = {"prod": (tuple(runs_all), bms)}
    res["prod"] = st
    if post:
        tables["prod"] = P.summary_table(post, wprod)
        hists["prod"] = post["age"][:2]
    target = f"{G}/{pv}/posterior_summary.csv"
    rep = dict(file=target, exists=os.path.exists(target))
    if rep["exists"] and "prod" in tables:
        f = pd.read_csv(target).set_index("parameter")
        t = tables["prod"].set_index("parameter")
        common = [p for p in f.index if p in t.index]
        num = ["mean", "median", "mode", "p16", "p84", "std", "rows", "runs"]
        diff = (t.loc[common, num] - f.loc[common, num]).abs().to_numpy().max() if common else np.inf
        rep.update(parameters_file=list(f.index), parameters_recomputed=list(t.index), max_abs_diff=float(diff),
                   reproduces=bool(diff < 1e-9 and set(f.index) == set(t.index)))
    info["reproduction"] = rep

    # cleaned rows for the literature variants: inside the fit's grid, runs of runs.txt
    in_grid = ((rows.distance_modulus >= grid[0][0] - 5e-4) & (rows.distance_modulus <= grid[0][1] + 5e-4)
               & (rows.extinction_ebv >= grid[1][0] - 5e-4) & (rows.extinction_ebv <= grid[1][1] + 5e-4))
    lrows = rows[in_grid]
    info["rows_outside_grid"] = int((~in_grid).sum())
    extra_runs = []
    if os.path.exists(runs_file):
        rl = set(int(x) for x in open(runs_file).read().split())
        extra_runs = sorted(int(x) for x in set(lrows.simulation_id.unique()) - rl)
        lrows_all = lrows
        lrows = lrows[lrows.simulation_id.isin(rl)]
    info["runs_not_in_runs_txt"] = extra_runs
    info["rows_used"] = int(len(lrows))
    runs_l = sorted(lrows.simulation_id.unique())
    info["runs_used"] = len(runs_l)
    best = float(lrows.ks_statistic.min())
    info["best_ks"] = best
    info["best_z"] = (best - m0) / s0
    b = lrows.loc[lrows.ks_statistic.idxmin()]
    info["best_cell"] = dict(run=int(b.simulation_id), age=float(b.age_gyr), mu=float(b.distance_modulus),
                             E=float(b.extinction_ebv))
    mu0c = lrows.distance_modulus - R * lrows.extinction_ebv
    in_box = ((mu0c >= pr["box_mu0"][0]) & (mu0c <= pr["box_mu0"][1])
              & (lrows.extinction_ebv >= pr["box_E68"][0] - 1e-6) & (lrows.extinction_ebv <= pr["box_E68"][1] + 1e-6))
    (ob0, ob1), (oe0, oe1) = spec["old_box"]
    in_old = ((lrows.distance_modulus >= ob0 - 1e-6) & (lrows.distance_modulus <= ob1 + 1e-6)
              & (lrows.extinction_ebv >= oe0 - 1e-6) & (lrows.extinction_ebv <= oe1 + 1e-6))
    sd_c = ladder_sd(pr)
    pr_noL, pr_all = prior_at(pr, pr["m_noL"], sd_c), prior_at(pr, pr["m_all"], sd_c)
    info["ladder"] = dict(m_noL=pr["m_noL"], m_all=pr["m_all"], half_split=abs(pr["m_all"] - pr["m_noL"]) / 2,
                          sd_mu0_adopted=pr["mu0_sd"], sd_mu0_conditional=sd_c)
    pr_sd08 = prior_at(pr, sd_mu0=0.8 * pr["mu0_sd"])
    V = {"box": dict(mode="flat", mask=in_box.values),
         "prior": dict(mode="prior"),
         "prior_noL": dict(mode="prior", pr=pr_noL), "prior_all": dict(mode="prior", pr=pr_all),
         "prior_k2": dict(mode="prior", k=2.0), "prior_k4": dict(mode="prior", k=4.0),
         "prior_eq": dict(mode="eq"), "prior_shift": dict(mode="prior", shift=best - m0),
         "prior_dgauss": dict(mode="dgauss", shift=best),
         "prior_prodcell": dict(mode="prodcell"),
         "prior_sum": dict(mode="sum"), "prior_sd08": dict(mode="prior", pr=pr_sd08)}
    if not is_prod:
        V = {"oldbox": dict(mode="flat", mask=in_old.values), **V}
    wtab = {}
    for name, kw in V.items():
        kw = dict(kw)
        pv_ = kw.pop("pr", pr)
        w = variant(lrows, kern, m0, s0, pv_, **kw)
        st, post, bms = describe(w, runs_l, mc, bins, lim, grid, pv_, counts, tmax, step)
        res[name] = st
        boot_means[name] = (tuple(runs_l), bms)
        wtab[name] = w
        if post:
            tables[name] = P.summary_table(post, w)
            hists[name] = post["age"][:2]
    if extra_runs:
        w = variant(lrows_all, kern, m0, s0, pr, mode="prior")
        ru = sorted(lrows_all.simulation_id.unique())
        st, post, bms = describe(w, ru, mc, bins, lim, grid, pr, counts, tmax, step)
        res["prior_allruns"] = st
        boot_means["prior_allruns"] = (tuple(ru), bms)
    # paired MC errors of the variant differences (STATCHECK R2): same resamples of the same run universe
    if res.get("prior") is not None:
        up, bp = boot_means["prior"]
        for name, (u, bv) in boot_means.items():
            if res.get(name) is None or name == "prior":
                continue
            if u == up and bv is not None:
                d = bv - bp
                d = d[np.isfinite(d)]
                res[name]["diff_vs_prior"] = res[name]["age_mean"] - res["prior"]["age_mean"]
                res[name]["mc_sd_diff_vs_prior"] = float(d.std()) if len(d) > 1 else None
            else:
                res[name]["diff_vs_prior"] = res[name]["age_mean"] - res["prior"]["age_mean"]
                res[name]["mc_sd_diff_vs_prior"] = None                # different run universe: not paired
    # minimiser frontier of the prior-family variants (STATCHECK R8a)
    steps = (float(dm_grid[2]), float(ebv_grid[2]))
    info["frontier"] = {nm: frontier(wtab.get(nm), lrows, pv_, grid, steps)
                        for nm, pv_ in (("prior", pr), ("prior_noL", pr_noL), ("prior_all", pr_all))}
    info["tolerance_curve"] = tolerance_curve(lrows, kern, m0, s0, pr, runs_l, counts)
    # per-run age coverage below the limit (STATCHECK O4: model-side gaps, a few 0.1 % of pairs)
    ages_grid = np.round(np.array(sorted(setup["ages"])), 3)
    have = lrows.groupby("simulation_id").age_gyr.apply(lambda x: set(np.round(x.values, 3)))
    gaps = {}
    for r in runs_l:
        miss = [float(t) for t in ages_grid if t < lim.get(int(r), -np.inf) - 1e-6 and t not in have.get(r, set())]
        if miss:
            gaps[int(r)] = miss
    info["age_gaps"] = dict(runs=len(gaps), pairs=int(sum(len(v) for v in gaps.values())),
                            pairs_expected=int(sum(int(np.sum(ages_grid < lim.get(int(r), -np.inf) - 1e-6)) for r in runs_l)),
                            by_run={str(k): v for k, v in list(gaps.items())[:2000]})
    # check: the strict rule re-implemented here (canonical tie-break) = posterior.weigh on the same rows
    if True:
        mine = variant(prow, kern, m0, s0, pr, mode="flat")
        chk = None
        if len(mine) and len(wprod):
            chk = float(abs(np.sum(mine.P_KS_normalized * mine.age_gyr) - np.sum(wprod.P_KS_normalized * wprod.age_gyr)))
        info["reimplementation_vs_weigh_age_diff"] = chk

    prof = ks_profile(lrows, m0, s0)
    prof.to_csv(f"{out}/ks_profile.csv", index=False)
    pri = res.get("prior")
    if pri:
        tot = float(np.hypot(pri["age_sd"], pri["mc_sd_mean"]))
        lad = [res[k]["age_mean"] for k in ("prior_noL", "prior", "prior_all") if res.get(k)]
        # rule half-range (STATCHECK R6): an estimator systematic (the ABC tolerance/kernel), quoted with the number
        RULE = ("prior", "prior_k2", "prior_k4", "prior_eq", "prior_shift")
        rv = {k: res[k]["age_mean"] for k in RULE if res.get(k)}
        rule_none = [k for k in RULE if not res.get(k)]
        rh = (max(rv.values()) - min(rv.values())) / 2
        fr = info["frontier"].get("prior") or {}
        info["primary"] = dict(variant="prior", age=pri["age_mean"], sd=pri["age_sd"], mc_sd_mean=pri["mc_sd_mean"],
                               total_sd=tot, rule_min=min(rv.values()), rule_max=max(rv.values()), rule_half_range=rh,
                               rule_variants=rv, rule_variants_without_cells=rule_none,
                               total_sd_with_rule=float(np.sqrt(tot ** 2 + rh ** 2)),
                               ladder_min=min(lad), ladder_max=max(lad),
                               ladder_half_range=(max(lad) - min(lad)) / 2, flag=pri["flag"], n_eff=pri["n_eff"],
                               frontier_fraction=fr.get("frontier_fraction"), frontier_weight=fr.get("frontier_weight"),
                               not_in_total="CRN-seed term (audit F07: removing it moves ages 0..+0.9 Gyr older), minimiser "
                                            "frontier truncation (frontier block), ladder (separate common systematic)",
                               text=f"{pri['age_mean']:.2f} ± {pri['age_sd']:.2f} (posterior sd) ± {pri['mc_sd_mean']:.2f} "
                                    f"(MC, runs) ± {rh:.2f} (rule, half-range {min(rv.values()):.2f}..{max(rv.values()):.2f}"
                                    + (f"; no cell: {', '.join(rule_none)}" if rule_none else "")
                                    + f") [ladder {min(lad):.2f}..{max(lad):.2f}]{pri['flag']}")
    else:
        info["primary"] = None
    info["variants"] = res
    info["seconds"] = round(time.time() - t0, 1)
    json.dump(info, open(f"{out}/summary.json", "w"), indent=1, default=float)
    flat = []
    for k, v in res.items():
        if v is None:
            flat.append({"variant": k, "status": "no cell passes"})
            continue
        r = {"variant": k, "status": "ok", **{x: y for x, y in v.items() if not isinstance(y, dict)}}
        r.update({f"edge_{x}": y for x, y in v["edges"].items()})
        flat.append(r)
    pd.DataFrame(flat).to_csv(f"{out}/summary.csv", index=False)
    for k, t in tables.items():
        t.to_csv(f"{out}/posterior_summary_{k}.csv", index=False)
    if hists:
        c = next(iter(hists.values()))[0]
        pd.DataFrame({"age": c, **{k: h for k, (cc, h) in hists.items()}}).to_csv(f"{out}/hist_age.csv", index=False)
    if not a.no_plots:
        plots(out, a.fit + ("" if not is_prod else " (production grid)"), hists, res, prof, m0, s0, pr)
    print(f"{a.fit} ({G}): null {m0:.5f} +- {s0:.5f}; best KS {best:.5f} (z {info['best_z']:+.2f}); rows {len(lrows)} "
          f"used ({info['rows_outside_grid']} outside grid, runs not in runs.txt: {len(extra_runs)})")
    print(f"  production rule reproduces {rep['file']}: {rep.get('reproduces')} (max |diff| {rep.get('max_abs_diff')})")
    if shift_ab or drop:
        print(f"  TEST OPTIONS: prior centre shift (sd units) {shift_ab}; dropped runs {drop}")
    if info["age_gaps"]["pairs"]:
        print(f"  WARNING: {info['age_gaps']['runs']} runs lack {info['age_gaps']['pairs']} of "
              f"{info['age_gaps']['pairs_expected']} (run, age) pairs below their age limit (no row at all)")
    fr = info["frontier"].get("prior")
    if fr:
        print(f"  frontier (prior): {fr['frontier_pairs']}/{fr['pairs']} pairs ({fr['frontier_fraction']:.3f}), weight "
              f"{fr['frontier_weight']:.3f}; age frontier {fr.get('age_frontier', float('nan')):.2f} vs rest "
              f"{fr.get('age_rest', float('nan')):.2f}; one-step bound {fr['age_mean_one_step_bound']:.3f} vs {fr['age_mean']:.3f}")
    print("  tolerance curve: " + "; ".join(f"k {k}: " + (f"{v['age_mean']:.2f} (n_eff {v['n_eff']:.0f}, MC {v['mc_sd_mean']:.2f})"
                                                       if v else "none") for k, v in info["tolerance_curve"].items()))
    for k, v in res.items():
        if v is None:
            print(f"  {k:15s} no cell passes")
            continue
        dd = f" d {v['diff_vs_prior']:+.3f} (paired MC {v['mc_sd_diff_vs_prior']:.3f})" if v.get("mc_sd_diff_vs_prior") is not None else ""
        print(f"  {k:15s} {v['age_mean']:6.2f} +- {v['age_sd']:4.2f} (MC {v['mc_sd_mean']:.2f}{dd}; median {v['age_median']:.2f}, "
              f"16-84 {v['age_p16']:.2f}-{v['age_p84']:.2f}) rows {v['rows']:5d} runs {v['runs']:4d}/{v['runs_total']} "
              f"n_eff {v['n_eff']:6.1f} top1Gyr {v['top1gyr']:.3f} ceil {v['age_ceiling']:.3f} trunc {v['truncating']:.3f} "
              f"mu0 {v['mu0_mean']:.3f} (z {v['z_mu0']:+.1f}) E {v['E_mean']:.4f} (z {v['z_E']:+.1f}) {v['flag']}")
    if info["primary"]:
        print(f"  PRIMARY: {info['primary']['text']}")
    print(f"  {out}  ({info['seconds']} s)")
    return info


if __name__ == "__main__":
    main()
