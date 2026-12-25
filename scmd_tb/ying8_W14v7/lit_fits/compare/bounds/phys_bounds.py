#!/usr/bin/env python3
"""Tests 2 and 3 (2026-12-25; user: "try your hardest", after the menu): physics bounds from independent measurements,
posterior-only (the fit's stored refined cells and its own 10,000-draw null; production's strict rule). The emulators and
the Monte Carlo sets stay as they are; a bound only removes sets whose physics is outside it (flat inside).
  2. composition from spectroscopy, Ying 2025 Table 4 (his priors, from high-resolution spectroscopy; lit_boxes L1-L8
     list the sources): [Fe/H] within 1 sd of the spectroscopic value; [alpha/Fe] = the set grid value nearest the
     spectroscopic one (the sets have [alpha/Fe] on a 0.2 grid); [M/H] = [Fe/H] + log10(0.694 10^[a/Fe] + 0.306) within
     1 sd (sd = hypot(sd_Fe, 0.85 sd_alpha)); [Fe/H] and [alpha/Fe] together.
  3. mixing length from independent calibrations, in units of DSEP's solar value (CMIXLA 1.941 in DSEP4's solar control
     namelists; Dotter et al. 2008 quote 1.938 with PHOENIX boundary conditions; the sets sample 1.0-2.5 uniformly, with
     KTTAU 0 Eddington or 5 PHOENIX): metal-poor calibrations do not agree on a sign but all sit near solar: alpha_MLT
     1.9 +- 0.15 for metal-poor GC giants with MIST's solar 1.82 (TRGB study, arXiv:2608.04801), 1.16-1.21 x solar for
     M92 with MESA (Frankel et al. 2026, arXiv:2611.25306), "slightly subsolar" for M92 with DSEP (Joyce & Chaboyer 2018,
     ApJ 856, 10). Bounds: >= 0.8 x solar (only strongly sub-solar removed), 0.85-1.15 x solar, 0.9-1.1 x solar.
Each bound alone, with the literature distance/reddening bounds (E68 >= E68 - 3 sd, mu0 within +-3 sd), and with those plus
the age ceiling 15.5 Gyr (bounds_scan.py). Also the physics of the young and old modes, for reference.
    phys_bounds.py FIT [FIT ...]   -> phys_<FIT>.txt next to this script"""
import os, sys
import numpy as np, pandas as pd
LF = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"; sys.path.insert(0, LF)
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
import posterior_lit as PL  # noqa: E402
from isochronetoolbox.scmd import posterior as P  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__))
C = ["ks_statistic", "simulation_id", "age_gyr", "distance_modulus", "extinction_ebv"]
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
VAR = {"M30": f"{GC}/m30_1000/var/varfeh-231.{{run}}", "M55": f"{GC}/m55a_1000/var/varfeh-190.{{run}}",
       "NGC4147": f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", "NGC5053": f"{GC}/ngc5053_1000/var/varfeh-225.{{run}}",
       "NGC5466": f"{GC}/ngc5466_1000/var/varfeh-200.{{run}}", "NGC6362": f"{GC}/ngc6362_1000/var/varfeh-108.{{run}}",
       "M15": f"{GC}/m15_1000/var/varfeh-227.{{run}}",
       "47Tuc": "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_d4v2_build/var/varfeh-077.{run}"}
# Ying 2025 Table 4 composition priors (spectroscopic; lit_boxes L1-L8): ([Fe/H], sd, [alpha/Fe], sd)
SPEC = {"M30": (-2.31, 0.10, 0.40, 0.10), "M55": (-1.90, 0.10, 0.40, 0.10), "NGC4147": (-1.82, 0.10, 0.38, 0.10),
        "NGC5053": (-2.25, 0.12, 0.35, 0.11), "NGC5466": (-2.00, 0.15, 0.21, 0.11), "NGC6362": (-1.08, 0.05, 0.32, 0.03),
        "M15": (-2.27, 0.10, 0.30, 0.10), "47Tuc": (-0.77, 0.05, 0.31, 0.05)}
SOLAR = 1.941
CEIL = 15.5


def mh(feh, afe):
    return feh + np.log10(0.694 * 10 ** afe + 0.306)


def post(y, K, m0, s0):
    w = PL.variant(y[C], K, m0, s0, None, mode="flat")
    if w.empty:
        return "nothing passes the cut", np.nan
    p = w.P_KS_normalized.values / w.P_KS_normalized.sum(); age = w.age_gyr.values
    a = np.sum(p * age); sd = np.sqrt(np.sum(p * (age - a) ** 2))
    o = np.argsort(age, kind="mergesort"); c = np.cumsum(p[o]); q = [age[o][min(np.searchsorted(c, v), len(c) - 1)] for v in (0.16, 0.5, 0.84)]
    mu0 = np.sum(p * (w.distance_modulus.values - PL.R * w.extinction_ebv.values)); e = np.sum(p * w.extinction_ebv.values)
    return (f"{a:5.2f} +- {sd:4.2f} (med {q[1]:5.2f}, {q[0]:5.2f}-{q[2]:5.2f}) old {p[age >= 14.5].sum():4.0%} "
            f"mu0 {mu0:.2f} E {e:.3f} n {w.simulation_id.nunique():3d}"), a


def scan(fit):
    V = f"{LF}/fits/{fit}_refined"
    cl = PL.SPEC.get(fit, {}).get("cluster", fit.split("_")[0].replace("M55A", "M55"))
    pr = PL.prior_of(cl)
    x = pd.read_csv(f"{V}/combined_2d_ks_results.csv", usecols=C)
    null = pd.read_csv(f"{V}/bootstrap_2d_ks_results.csv").ks_statistic.values; K = PL.Kernel(null); m0, s0 = null.mean(), null.std()
    var = PL.SPEC.get(fit, {}).get("var", VAR[cl])
    if fit.startswith("M55") and not fit.startswith("M55A"):
        var = var.replace("m55a_1000", "m55_1000")
    ph = P.read_mc_inputs(var, sorted(x.simulation_id.unique())).set_index("simulation_id")
    x = x[x.simulation_id.isin(ph.index)].copy()
    for k in ("FeH", "alphafe", "CMIXLA", "KTTAU"):
        x[k] = x.simulation_id.map(ph[k]).values
    x["MH"] = mh(x.FeH, x.alphafe)
    fe0, sfe, a0, sa = SPEC[cl]; mh0 = mh(fe0, a0); smh = float(np.hypot(sfe, 0.85 * sa))
    agrid = np.unique(np.round(ph.alphafe, 2)); anear = agrid[np.argmin(np.abs(agrid - a0))]
    mu0 = x.distance_modulus - PL.R * x.extinction_ebv
    elo = max(0.0, pr["E68"] - 3 * pr["E68_sd"]); mlo, mhi = pr["mu0"] - 3 * pr["mu0_sd"], pr["mu0"] + 3 * pr["mu0_sd"]
    litb = ((x.extinction_ebv >= elo - 1e-9) & mu0.between(mlo - 1e-9, mhi + 1e-9)).values
    ceil = (x.age_gyr <= CEIL + 1e-6).values
    out = [f"{fit}, cluster {cl}: {x.simulation_id.nunique()} sets; null {m0:.4f} +- {s0:.4f}",
           f"spectroscopic (Ying Table 4): [Fe/H] {fe0} +- {sfe}, [alpha/Fe] {a0} +- {sa} (nearest set value {anear}), "
           f"[M/H] {mh0:.2f} +- {smh:.2f}; set grid [alpha/Fe] {list(agrid)}; DSEP solar CMIXLA {SOLAR}",
           f"literature distance/reddening bounds: E68 >= {elo:.4f}, mu0 {mlo:.3f}-{mhi:.3f}; ceiling {CEIL} Gyr",
           "columns: posterior age mean +- sd (median, 16-84%), weight >= 14.5 Gyr, mu0, E, sets carrying weight"]
    PB = [("no physics bound", np.ones(len(x), bool)),
          (f"2a [Fe/H] {fe0 - sfe:.2f} to {fe0 + sfe:.2f}", x.FeH.between(fe0 - sfe, fe0 + sfe).values),
          (f"2b [alpha/Fe] = {anear}", (np.abs(x.alphafe - anear) < 1e-6).values),
          (f"2c [M/H] {mh0 - smh:.2f} to {mh0 + smh:.2f}", x.MH.between(mh0 - smh, mh0 + smh).values),
          ("2d 2a and 2b", (x.FeH.between(fe0 - sfe, fe0 + sfe) & (np.abs(x.alphafe - anear) < 1e-6)).values),
          (f"3a CMIXLA >= {0.8 * SOLAR:.2f} (0.8 solar)", (x.CMIXLA >= 0.8 * SOLAR).values),
          (f"3b CMIXLA {0.85 * SOLAR:.2f}-{1.15 * SOLAR:.2f} (0.85-1.15)", x.CMIXLA.between(0.85 * SOLAR, 1.15 * SOLAR).values),
          (f"3c CMIXLA {0.9 * SOLAR:.2f}-{1.1 * SOLAR:.2f} (0.9-1.1)", x.CMIXLA.between(0.9 * SOLAR, 1.1 * SOLAR).values),
          ("2d + 3b", (x.FeH.between(fe0 - sfe, fe0 + sfe) & (np.abs(x.alphafe - anear) < 1e-6)
                       & x.CMIXLA.between(0.85 * SOLAR, 1.15 * SOLAR)).values),
          ("2c + 3b", (x.MH.between(mh0 - smh, mh0 + smh) & x.CMIXLA.between(0.85 * SOLAR, 1.15 * SOLAR)).values)]
    for olab, om in (("no distance/reddening bounds, no ceiling", np.ones(len(x), bool)),
                     ("literature distance/reddening bounds", litb),
                     (f"literature bounds + ceiling {CEIL}", litb & ceil)):
        out.append(f"== {olab}")
        for plab, pm in PB:
            txt, _ = post(x[pm & om], K, m0, s0)
            out.append(f"   {plab:36s} {txt}")
    # physics of the modes (strict posterior, no bounds)
    w = PL.variant(x[C], K, m0, s0, None, mode="flat")
    w = w.merge(ph[["FeH", "alphafe", "CMIXLA", "KTTAU"]], left_on="simulation_id", right_index=True)
    out.append("== physics of the modes (strict posterior, no bounds; weighted means)")
    for lab, m in (("young < 14.5 Gyr", w.age_gyr < 14.5), ("old >= 14.5 Gyr", w.age_gyr >= 14.5), ("all", w.age_gyr > 0)):
        if m.sum() == 0:
            out.append(f"   {lab}: no weight"); continue
        p = w.P_KS_normalized[m].values; p = p / p.sum(); g = w[m]
        out.append(f"   {lab:17s} weight {w.P_KS_normalized[m].sum() / w.P_KS_normalized.sum():4.0%}: [Fe/H] {np.sum(p * g.FeH):+.2f}, "
                   f"[a/Fe] {np.sum(p * g.alphafe):.2f}, [M/H] {np.sum(p * mh(g.FeH, g.alphafe)):+.2f}, CMIXLA {np.sum(p * g.CMIXLA):.2f} "
                   f"({np.sum(p * g.CMIXLA) / SOLAR:.2f} solar), KTTAU=5 (PHOENIX) share {np.sum(p * (g.KTTAU == 5)):.0%}")
    txt = "\n".join(out); open(f"{HERE}/phys_{fit}.txt", "w").write(txt + "\n"); print(txt + "\n")


if __name__ == "__main__":
    for f in sys.argv[1:]:
        scan(f)
