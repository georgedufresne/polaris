#!/usr/bin/env python3
"""S1_boxes: one rule for every cluster -> literature (mu0, E68) boxes, Gaussian priors, grid rectangles, coverage of
the existing grids and the grid additions.  Inputs are the isochrone-independent family tables of the L1-L8 reports
(transcribed below with their report section) and the L0 coefficients.  Output: S1_scripts/boxes_core.json and a
text summary on stdout.
    make_boxes.py
Rule (see BOXES.md section 1):
  m_all = weighted mean of all isochrone-independent method families, including the Gaia-parallax-anchored
          Leavitt-law family of Lengen+2026 (sigma = its stat (+) 0.04 zero point), for anchors and hosts alike;
  m_noL = the same without the Lengen family;  mu0 = (m_all + m_noL)/2;
  sd_mu0^2 = sf^2 + sys^2 + (|m_all - m_noL|/2)^2 + (sd_R E68)^2 + zp^2, sf = formal error of m_noL scaled by
          sqrt(chi2_nu) if chi2_nu > 1 (the Lengen disagreement enters only through the half-difference), sys = 0.05 distance-ladder systematic (0.04 EB Teff scale for 47 Tuc, whose
          distance is EB + SMC-referenced parallax + kinematics), zp = 0.02 ACS F606W zero point; floor 0.03;
  E(B-V): the L report's isochrone-independent consensus (Johnson / SF11 scale), sd floored at max(0.01, 0.1 E);
  E68 = 1.06 E(B-V); sd_E68^2 = (1.06 sd_E)^2 + (0.04 E)^2 + sd_DR^2 (differential reddening, E68 units);
  R = 2.68: mu606 = mu0 + R E68; box = mu0 +- 3 sd (implied mu0 = mu606 - R E68) x E68 +- 3 sd (E68 >= 0)."""
import json

import numpy as np

A606, K68, R, SD_R, SD_K = 2.84, 1.06, 2.68, 0.10, 0.04          # L0_conversions.json "acs"
ZP = 0.02                                                         # ACS F606W zero point (L8 sect. 8, Brogaard+2017)


def wmean(vals):
    v = np.array([x[0] for x in vals]); s = np.array([x[1] for x in vals])
    w = 1 / s**2
    m = np.sum(w * v) / w.sum()
    sw = 1 / np.sqrt(w.sum())
    chi2 = np.sum(w * (v - m) ** 2)
    nu = max(len(v) - 1, 1)
    return m, sw, chi2, nu


def lengen_sd(stat):
    return float(np.hypot(stat, 0.04))


# families: (label, mu0, sigma); 'L' = the Lengen+2026 value (mu_fit, stat) -- its sigma is set by the rule
C = {
    "NGC4147": dict(  # L1 sect. A7 table
        fam=[("AF2018 RRc Fourier", 16.400, 0.073), ("Cerny2020 HB/omega Cen DEB", 16.37, 0.116),
             ("BV21 Gaia EDR3 subdwarfs", 16.270, 0.080), ("Hernitschek2019 PS1 RRab", 16.34, 0.12),
             ("AF2004 RRL (via BV21)", 16.13, 0.12)],
        L=(16.185, 0.033), kind="host", ebv=0.021, ebv_sd=0.005, dr68=0.005, sys=0.05,
        ebv_src="SF11 0.022 (ACS field), SFD 0.026, VdB24 0.024, Harris 0.02 (L1 B4)"),
    "NGC6362": dict(  # L2 sect. A9 table, RR Lyrae input at the Fourier/LMC scale (L2: 14.49 +- 0.05), Lengen separate
        fam=[("EB Kaluzny2015", 14.511, 0.064), ("Gaia DR3 parallax (Cruz Reyes2024)", 14.418, 0.17),
             ("Gaia+HST kinematic (BV21)", 14.44, 0.10), ("RR Lyrae Fourier/LMC scale (AF2018, AF2024, Olech2001)", 14.49, 0.05),
             ("Cerny2020 HB/omega Cen DEB", 14.486, 0.108), ("SX Phe (AF2018)", 14.512, 0.15),
             ("subdwarfs (BV21, O'Malley2017)", 14.44, 0.075)],
        L=(14.3166, 0.0227), kind="anchor", ebv=0.068, ebv_sd=0.010, dr68=0.002, sys=0.05,
        ebv_src="SF11 0.064, AF2018 RRab 0.063, KW2001 0.073, Olech2001 0.080, VdB24 maps 0.069 (L2 B4)"),
    "M55": dict(  # L3 sect. A5 table
        fam=[("Gaia EDR3 parallax (VB21/BV21/CR24/G23)", 13.45, 0.11), ("Gaia EDR3 kinematic (BV21)", 13.58, 0.10),
             ("EB V54 Kaluzny2014", 13.58, 0.086), ("BV21 Gaia EDR3 subdwarfs", 13.58, 0.08),
             ("VdB&D2018 Gaia DR2 subdwarfs", 13.54, 0.08), ("Cerny2020 HB/omega Cen DEB", 13.53, 0.108)],
        L=(13.4272, 0.0328), kind="anchor", ebv=0.113, ebv_sd=0.012, dr68=0.002, sys=0.05,
        ebv_src="SF11 0.117, Alves2014 NIR 0.097, Olech1999 RRab 0.11, Richter1999 Stromgren 0.11, Cerny2020 0.12 (L3 B3)"),
    "M30": dict(  # L4 sect. A5 table (values moved to E(B-V) 0.045)
        fam=[("Gaia parallax (VB21-0.007, CR24, G24)", 14.45, 0.19), ("BV21 Gaia kinematic", 14.69, 0.12),
             ("BV21 Gaia EDR3 subdwarfs", 14.68, 0.08), ("HST-FGS/TGAS subdwarfs (Chaboyer2017, O'Malley2017)", 14.79, 0.12),
             ("Hipparcos subdwarfs (Carretta2000, Sandquist1999)", 14.75, 0.10), ("RRL Fourier + SX Phe (Kains2013)", 14.555, 0.11),
             ("Cerny2020 HB/omega Cen DEB", 14.51, 0.11), ("SkyMapper giants (Huang2019)", 14.65, 0.13)],
        L=(14.3722, 0.0326), kind="anchor", ebv=0.045, ebv_sd=0.010, dr68=0.003, sys=0.05,
        ebv_src="SF11 0.044, SFD 0.051, DB2000 0.05, Sandquist1999 0.052, Cerny2020 0.04 (L4 B2/D)"),
    "NGC5053": dict(  # L5 sect. 5 family table
        fam=[("RR Lyrae PL/Fourier (9 values)", 16.12, 0.07), ("subdwarf MS fitting (BV21, Chaboyer17, O'Malley17)", 16.31, 0.08),
             ("Cerny2020 HB/omega Cen DEB", 16.19, 0.12)],
        L=(15.94, 0.03), kind="host", ebv=0.015, ebv_sd=0.004, dr68=0.002, sys=0.05,
        ebv_src="SF11 0.0149 (ACS field), Harris 0.01, VdB24 0.016, Nemec 0.018 (L5 sect. 4)"),
    "NGC5466": dict(  # L6 sect. 5 family table
        fam=[("RR Lyrae PL/Fourier (8 values, at E 0.015)", 15.977, 0.07), ("subdwarf MS fitting (BV21, Chaboyer17, O'Malley17)", 16.07, 0.08),
             ("Cerny2020 HB/omega Cen DEB", 15.98, 0.12), ("Gaia DR3 parallax (CR24)", 16.11, 0.39)],
        L=(15.77, 0.03), kind="host", ebv=0.015, ebv_sd=0.005, dr68=0.002, sys=0.05,
        ebv_src="SF11 0.0149 (ACS field), VdB24 0.016, SFD 0.017-0.02, Planck 0.02, Lallement 0.01 (L6 sect. 4)"),
    "M15": dict(  # L7 sect. A8 inputs
        fam=[("Bhardwaj2021 RRL NIR", 15.196, 0.047), ("Bhardwaj2021 T2Cep Ks", 15.18, 0.057),
             ("HST kinematic (BV21)", 15.08, 0.090), ("Gaia cluster parallax (VB21/CR24)", 15.15, 0.24),
             ("Li2023 Gaia DR3 RRL", 15.18, 0.08), ("Muraveva2025 RRL", 15.08, 0.08), ("Cerny2020 HB/omega Cen DEB", 15.11, 0.10)],
        L=(14.875, 0.025), kind="host", ebv=0.095, ebv_sd=0.010, dr68=0.005, sys=0.05,
        ebv_src="SF11 0.094, Harris 0.10, VdB24 0.101, DB2000 FIR 0.11 x 0.86 (L7 B2/D)"),
    "47Tuc": dict(  # L8 sect. 6 composites
        fam=[("EBs (Thompson2020, Brogaard2017)", 13.27, 0.045), ("Gaia parallax SMC-referenced (Maiz Apellaniz2021, Chen2018)", 13.27, 0.035),
             ("kinematic (BV21, Baumgardt2019, Watkins2015)", 13.26, 0.06), ("white dwarfs", 13.30, 0.10),
             ("BV21 Gaia EDR3 subdwarfs", 13.22, 0.08)],
        L=(13.1916, 0.0647), kind="anchor", ebv=0.028, ebv_sd=0.007, dr68=0.005, sys=0.04,
        ebv_src="SF11 0.028, SFD x 0.86-0.88 0.028, Gratton2003 spectroscopic 0.024, Na D 0.020, Harris 0.04 (L8 5e)"),
}

# existing grids (refined setup.json dm_grid/ebv_grid) and stage-1 steps, per fit; production box
FITS = {
    "M15_DSEP4": ("M15", (15.30, 15.60), (0.0, 0.12), 0.005, "yingbox E>=0.08", ((15.3, 15.6), (0.08, 0.12))),
    "M15_W": ("M15", (15.15, 15.60), (0.0, 0.12), 0.01, "yingbox mu>=15.3, E>=0.08", ((15.3, 15.6), (0.08, 0.12))),
    "M15_yingiso": ("M15", (15.30, 15.60), (0.0, 0.12), 0.005, "whole grid", ((15.3, 15.6), (0.0, 0.12))),
    "47Tuc_DSEP4": ("47Tuc", (13.15, 13.55), (0.0, 0.05), 0.005, "D17 mu<=13.45", ((13.15, 13.45), (0.0, 0.05))),
    "47Tuc_W": ("47Tuc", (13.15, 13.55), (0.0, 0.05), 0.005, "D17 mu<=13.45", ((13.15, 13.45), (0.0, 0.05))),
    "M30_W": ("M30", (14.60, 14.90), (0.0, 0.10), 0.01, "whole grid", ((14.6, 14.9), (0.0, 0.10))),
    "M55_W": ("M55", (13.80, 14.10), (0.08, 0.15), 0.01, "whole grid", ((13.8, 14.1), (0.08, 0.15))),
    "NGC4147_W": ("NGC4147", (16.20, 16.50), (0.0, 0.03), 0.01, "whole grid", ((16.2, 16.5), (0.0, 0.03))),
    "NGC4147_yingiso": ("NGC4147", (16.20, 16.50), (0.0, 0.03), 0.01, "whole grid", ((16.2, 16.5), (0.0, 0.03))),
    "NGC5053_W": ("NGC5053", (16.10, 16.40), (0.0, 0.03), 0.01, "whole grid", ((16.1, 16.4), (0.0, 0.03))),
    "NGC5466_W": ("NGC5466", (15.95, 16.25), (0.0, 0.03), 0.01, "whole grid", ((15.95, 16.25), (0.0, 0.03))),
    "NGC6362_W": ("NGC6362", (14.40, 14.80), (0.05, 0.10), 0.01, "whole grid", ((14.4, 14.8), (0.05, 0.10))),
}
YING_T4 = {"M15": ((15.3, 15.6), (0.08, 0.15)), "47Tuc": ((13.15, 13.45), (0.0, 0.05)), "M30": ((14.6, 14.9), (0.0, 0.10)),
           "M55": ((13.8, 14.1), (0.08, 0.15)), "NGC4147": ((16.2, 16.5), (0.0, 0.03)), "NGC5053": ((16.1, 16.4), (0.0, 0.03)),
           "NGC5466": ((15.95, 16.25), (0.0, 0.03)), "NGC6362": ((14.4, 14.8), (0.05, 0.10))}


def fl(x, s):
    return np.floor(x / s + 1e-9) * s


def ce(x, s):
    return np.ceil(x / s - 1e-9) * s


def rect(mu0, smu, e, se, k):
    elo, ehi = max(0.0, e - k * se), e + k * se
    return (mu0 - k * smu + R * elo, mu0 + k * smu + R * ehi), (elo, ehi)


rng = np.random.default_rng(1)
out = {}
for cl, c in C.items():
    fam = c["fam"]
    Lv = (c["L"][0], lengen_sd(c["L"][1]))
    m_noL, s_noL, chi_noL, nu_noL = wmean([(v, s) for _, v, s in fam])
    m_all, s_all, chi_all, nu_all = wmean([(v, s) for _, v, s in fam] + [Lv])
    sf = s_noL * np.sqrt(max(1.0, chi_noL / nu_noL))   # scatter among the non-Lengen families; Lengen enters via half
    mu0 = 0.5 * (m_all + m_noL)
    half = 0.5 * abs(m_all - m_noL)
    ebv_sd = max(c["ebv_sd"], 0.01, 0.1 * c["ebv"])
    e68 = K68 * c["ebv"]
    se68 = float(np.sqrt((K68 * ebv_sd) ** 2 + (SD_K * c["ebv"]) ** 2 + c["dr68"] ** 2))
    smu_lit = float(np.sqrt(sf**2 + c["sys"] ** 2 + half**2))
    smu = float(max(0.03, np.sqrt(smu_lit**2 + (SD_R * e68) ** 2 + ZP**2)))
    mu606 = mu0 + R * e68
    box_mu0 = (mu0 - 3 * smu, mu0 + 3 * smu)
    box_e = (max(0.0, e68 - 3 * se68), e68 + 3 * se68)
    (r3m, r3e) = rect(mu0, smu, e68, se68, 3)
    (r4m, r4e) = rect(mu0, smu, e68, se68, 4)
    g3 = ((round(fl(r3m[0], 0.01), 2), round(ce(r3m[1], 0.01), 2)), (round(fl(r3e[0], 0.005), 3), round(ce(r3e[1], 0.005), 3)))
    g4 = ((round(fl(r4m[0], 0.01), 2), round(ce(r4m[1], 0.01), 2)), (round(fl(r4e[0], 0.005), 3), round(ce(r4e[1], 0.005), 3)))
    out[cl] = dict(m_all=m_all, s_all=s_all, chi2_all=chi_all, nu_all=nu_all, m_noL=m_noL, s_noL=s_noL, chi2_noL=chi_noL,
                   nu_noL=nu_noL, lengen=Lv, lengen_kind=c["kind"], sf=sf, sys=c["sys"], half=half, mu0=mu0,
                   mu0_sd_lit=smu_lit, mu0_sd=smu, ebv=c["ebv"], ebv_sd_lit=c["ebv_sd"], ebv_sd=ebv_sd, dr68=c["dr68"],
                   E68=e68, E68_sd=se68, mu606=mu606, mu606_sd=float(np.sqrt(smu**2 + (R * se68) ** 2)),
                   box_mu0=box_mu0, box_E68=box_e, grid3=g3, grid4=g4, families=fam, ebv_src=c["ebv_src"],
                   ying_t4=YING_T4[cl])
    print(f"== {cl}: m_all {m_all:.3f} +- {s_all:.3f} (chi2 {chi_all:.2f}/{nu_all}); m_noL {m_noL:.3f} +- {s_noL:.3f} "
          f"(chi2 {chi_noL:.2f}/{nu_noL}); Lengen {Lv[0]:.3f} +- {Lv[1]:.3f} ({c['kind']})")
    print(f"   mu0 {mu0:.3f}; sd: sf {sf:.3f} sys {c['sys']:.3f} half {half:.3f} -> lit {smu_lit:.3f}; + R {SD_R*e68:.4f} "
          f"+ zp {ZP} -> {smu:.3f}")
    print(f"   E(B-V) {c['ebv']:.3f} +- {c['ebv_sd']:.3f} -> floor {ebv_sd:.3f}; E68 {e68:.4f} +- {se68:.4f}; mu606 {mu606:.3f}")
    print(f"   box mu0 {box_mu0[0]:.3f}-{box_mu0[1]:.3f}, E68 {box_e[0]:.4f}-{box_e[1]:.4f}; 3s rect mu606 {r3m[0]:.3f}-{r3m[1]:.3f} "
          f"-> grid {g3}; 4s rect -> {g4}")

# coverage of the existing grids, and additions (aligned to each fit's stage-1 lattice; dm step 0.01)
N = 400000
for f, (cl, gm, ge, estep, prodtag, pbox) in FITS.items():
    b = out[cl]
    res = {}
    for k in (3, 2):
        m0 = rng.uniform(b["mu0"] - k * b["mu0_sd"], b["mu0"] + k * b["mu0_sd"], N)
        e = rng.uniform(max(0, b["E68"] - k * b["E68_sd"]), b["E68"] + k * b["E68_sd"], N)
        mu = m0 + R * e
        inside = (mu >= gm[0] - 1e-9) & (mu <= gm[1] + 1e-9) & (e >= ge[0] - 1e-9) & (e <= ge[1] + 1e-9)
        res[f"box{k}s"] = float(inside.mean())
    m0 = rng.normal(b["mu0"], b["mu0_sd"], N)
    e = rng.normal(b["E68"], b["E68_sd"], N)
    e = np.where(e < 0, np.nan, e)
    ok = ~np.isnan(e)
    mu = m0 + R * e
    inside = (mu >= gm[0] - 1e-9) & (mu <= gm[1] + 1e-9) & (e >= ge[0] - 1e-9) & (e <= ge[1] + 1e-9)
    res["prior_mass"] = float(inside[ok].mean())
    # additions: new rectangles (3 sigma flat box, 4 sigma for the prior), aligned outward to the stage-1 lattice
    adds = {}
    for tag, ((nm0, nm1), (ne0, ne1)) in (("box3s", b["grid3"]), ("prior4s", b["grid4"])):
        nm0, nm1 = min(nm0, gm[0]), max(nm1, gm[1])
        e_lat0 = ge[0] - ce((ge[0] - ne0) / estep, 1) * estep if ne0 < ge[0] else ge[0]
        e_lat1 = ge[1] + ce((ne1 - ge[1]) / estep, 1) * estep if ne1 > ge[1] else ge[1]
        e_lat0 = max(0.0, round(e_lat0, 4)); e_lat1 = round(e_lat1, 4)
        new = dict(dm_grid=[round(nm0, 2), round(nm1 + 0.005, 3), 0.01], ebv_grid=[e_lat0, round(e_lat1 + estep / 2, 4), estep])
        slabs = []
        if nm0 < gm[0] - 1e-9:
            slabs.append(f"dm {nm0:.2f}-{gm[0]-0.01:.2f} x E {e_lat0:.3f}-{e_lat1:.3f}")
        if nm1 > gm[1] + 1e-9:
            slabs.append(f"dm {gm[1]+0.01:.2f}-{nm1:.2f} x E {e_lat0:.3f}-{e_lat1:.3f}")
        if e_lat0 < ge[0] - 1e-9:
            slabs.append(f"dm {gm[0]:.2f}-{gm[1]:.2f} x E {e_lat0:.3f}-{ge[0]-estep:.3f}")
        if e_lat1 > ge[1] + 1e-9:
            slabs.append(f"dm {gm[0]:.2f}-{gm[1]:.2f} x E {ge[1]+estep:.3f}-{e_lat1:.3f}")
        nmu_old = int(round((gm[1] - gm[0]) / 0.01)) + 1
        ne_old = int(round((ge[1] - ge[0]) / estep)) + 1
        nmu = int(round((nm1 - nm0) / 0.01)) + 1
        nE = int(round((e_lat1 - e_lat0) / estep)) + 1
        new["slabs"] = slabs or ["none: the existing grid already covers it"]
        new["cells_per_age_old"] = nmu_old * ne_old
        new["cells_per_age_new"] = nmu * nE
        new["needs_new_runs"] = bool(slabs)
        adds[tag] = new
    out.setdefault("fits", {})[f] = dict(cluster=cl, grid_mu606=gm, grid_E68=ge, stage1_E_step=estep, production=prodtag,
                                         production_box=pbox, coverage=res, additions=adds)
    print(f"-- {f}: grid {gm} {ge}; coverage box3s {res['box3s']:.3f} box2s {res['box2s']:.3f} prior {res['prior_mass']:.3f}")
    for tag, a in adds.items():
        print(f"   {tag}: dm_grid {a['dm_grid']} ebv_grid {a['ebv_grid']}; cells/age {a['cells_per_age_old']} -> "
              f"{a['cells_per_age_new']}; {'; '.join(a['slabs'])}")

json.dump(out, open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/S1_scripts/boxes_core.json", "w"),
          indent=1, default=float)
