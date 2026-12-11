"""Write L5_NGC5053.json (values transcribed from L5_NGC5053.md)."""
import json

OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L5_NGC5053.json"


def D(value, kind, es, esy, method, ind, red, src, where, ver, notes=""):
    return dict(value=value, kind=kind, err_stat=es, err_sys=esy, method=method, isochrone_independent=ind,
                reddening_assumed=red, source=src, where=where, verified_in_original=ver, notes=notes)


def R(ebv, err, scale, method, ind, src, where, ver, notes=""):
    return dict(ebv=ebv, err=err, scale=scale, method=method, isochrone_independent=ind, source=src, where=where,
                verified_in_original=ver, notes=notes)


def A(age, es, esy, txt, feh, dist, red, method, models, data, short, src, where, t7, ar, ver, notes=""):
    return dict(age=age, err_stat=es, err_sys=esy, err_text=txt, feh=feh, distance=dist, reddening=red, method=method,
                models=models, data=data, short_ref=short, source=src, where=where, in_ying2025_table7=t7,
                absolute_or_relative=ar, verified_in_original=ver, notes=notes)


BV = "Baumgardt & Vasiliev 2021, MNRAS 505, 5957, arXiv:2105.09526"
distances = [
    D(15.9405, "mu0", 0.0285, 0.04, "Gaia DR3 Wesenheit G_W Leavitt law, 5 RRab + 4 RRc, zero point from 37 Gaia-parallax anchor GCs",
      True, "none (Wesenheit)", "Lengen et al. 2026, A&A 706, A87, arXiv:2509.16331", "CDS J/A+A/706/A87 tablee3 row 9", True,
      "-0.28 vs BV21; global offset vs BV21 -0.15 (anchors)/-0.17 (hosts); ladder-scale question"),
    D(16.12, "mu0", 0.04, 0.10, "RR Lyrae Fourier-decomposition M_V calibrations (RRab K=0.41, RRc zp 1.061; LMC 18.5 / HST RR Lyr)",
      True, "E(B-V) 0.018 (Nemec 2004), R 3.2", "Arellano Ferro, Giridhar & Bramich 2010, MNRAS 402, 226, arXiv:0910.2068",
      "abstract l.71; Discussion l.1184-1187; Tables l.363, 390", True, "RRab 16.12 +- 0.03, RRc 16.12 +- 0.05 (sd of mean)"),
    D(16.05, "mu0", 0.12, None, "SX Phe PL (Jeon+2004 16.36 kpc; Nemec+1994 16.08 kpc)", True, "E(B-V) 0.018",
      "Arellano Ferro et al. 2010, arXiv:0910.2068", "l.1135-1137", True, "D 16.36 +- 0.85 / 16.08 +- 0.98 kpc -> mu0 16.07 / 16.03"),
    D(16.15, "mu0", 0.05, None, "homogeneous RRab Fourier calibrations (d 17.0 +- 0.4 kpc)", True, "E(B-V) 0.02",
      "Arellano Ferro 2024, Proc. IAU Symp. 376, arXiv:2306.01175", "Table T2:distance, AAF.tex l.505", True,
      "RRc 16.7 +- 0.4 kpc -> 16.11; SX Phe AF11 17.1 +- 1.1 -> 16.17, CS12 17.7 +- 1.2 -> 16.24; same team as AF2010 (correlated)"),
    D(16.11, "mu0", 0.035, None, "PS1 3pi RRab PL (Sesar+2017), 4 RRab, structural fit D 16.66 +0.28/-0.26 kpc", True, "SFD (PS1)",
      "Hernitschek et al. 2019, ApJ 871, 49, arXiv:1811.10808", "Table tab:gc l.1172; tab:gc_comparison l.1351", True),
    D(16.11, "mu0", 0.02, 0.05, "Gaia G-band M_G-[Fe/H] relation calibrated on Gaia parallaxes, RRab N 5, <d> 16.70 sd 0.16 kpc",
      True, "per-star SFD-based", "Li, X.-Y. et al. 2023, ApJ 944, 88, arXiv:2206.07668", "Table 4 l.368 (RRab), l.398 (RRc 17.33 kpc -> 16.19)", True),
    D(16.14, "mu0", 0.025, 0.05, "Gaia DR3 RRL distances from Garofalo+2022 M_G-[Fe/H] (Gaia EDR3 parallax calibration), N 8, sd 0.07",
      True, "E(B-V) 0.01 (Harris)", "Muraveva et al. 2025, arXiv:2407.05815", "Table tab:gc l.412", True),
    D(16.19, "mu0", 0.10, None, "HB (blue ZAHB) alignment to omega Cen DEB-anchored scale (BV21 label 'TRGB')", True, "E(B-V) 0.01 (Harris)",
      "Cerny et al. 2020, arXiv:2012.09701", "Table 1 l.55", True),
    D(16.28, "mu0", 0.08, None, "BV21 own Gaia-EDR3 subdwarf MS fitting (D 18.030 +0.677/-0.652 kpc)", True, "Dotter 2010 E + Sirianni",
      BV, "findis_tab.tex l.49", True),
    D(16.47, "(m-M)_F606W", 0.10, None, "HST-parallax subdwarf MS fitting (ISO-V; ISO-P 16.58 +- 0.13); mu0 = 16.41 with A606 2.81 x 0.02",
      True, "E(B-V)_FIR 0.02 (Dutra & Bica 2000), E68 = 0.984 E(B-V)", "Chaboyer et al. 2017, ApJ 835, 152",
      "Table table:HSTresults l.576", True, "apparent F606W modulus = our mu606 scale"),
    D(16.31, "(m-M)_V", 0.10, None, "MS fitting with isochrones calibrated on Gaia-TGAS/Hip/HST subdwarfs (pi10 combined); mu0 16.25",
      True, "E(B-V)_FIR 0.02", "O'Malley, Gilligan & Chaboyer 2017, ApJ 838, 162, arXiv:1703.01915", "Table table:Results l.319; pi12 16.34 l.360", True,
      "semi-empirical; BV21 label 'CMD fitting' 16.28"),
    D(16.04, "mu0", 0.04, None, "RR Lyrae (Nemec 2004)", True, "E(B-V) 0.018?", "Nemec 2004, AJ 127, 2185 (via BV21)", "BV21 distab l.332", False,
      "original not readable"),
    D(16.13, "mu0", 0.16, None, "WISE mid-IR RR Lyrae PLZ", True, "small (mid-IR)", "Dambis et al. 2014, MNRAS (via BV21)", "BV21 distab l.351", False),
    D(16.8, "mu0 (1/plx)", 0.55, None, "Gaia EDR3 cluster parallax 0.050 +- 0.011 mas (0.043 after BV21 -0.007 shift)", True, "none",
      "Vasiliev & Baumgardt 2021, MNRAS 505, 5978, arXiv:2102.09568", "VizieR J/MNRAS/505/5978 tablea1 row 32", True,
      "S/N ~4; no weight. Cruz Reyes+2024: 46.06 +- 11.50 muas; Gontcharov24 own DR3 0.041 +- 0.015"),
    D(16.220, "mu0", 0.029, None, "BV21 mean (19 literature values + own subdwarf + parallax term)", False, "each paper's own",
      BV, "findis_tab.tex l.49; distab.tex l.330-358", True,
      "3 of 19 inputs (Dekany09 16.31, ArellanoFerro11 16.32, Bhardwaj20 16.40) are M53 values copied in error; removing them -0.023; ~half of the rest CMD/ZAHB fits"),
    D(16.10, "mu0", 0.05, None, "RR Lyrae pulsational properties (pulsation/HB models)", False, "?", "Cassisi et al. 2001, MNRAS (via BV21)", "BV21 distab l.331", False),
    D(16.12, "mu0", 0.13, None, "theoretical RR Lyrae period-amplitude/PLZ", False, "?", "Bono et al. 2007, A&A (via BV21)", "BV21 distab l.333", False),
    D(16.18, "mu0", 0.07, None, "ZAHB", False, "?", "Ferraro et al. 1999, AJ 118, 1738 (via BV21)", "BV21 distab l.330", False),
    D(16.25, "(m-M)_F606W", None, None, "Victoria-Regina ZAHB fit; mu0 16.20", False, "E(B-V) 0.017 (SFD)", "VandenBerg et al. 2013, ApJ 775, 134, arXiv:1308.2257", "Fig. 11 panel", True),
    D(16.22, "(m-M)_V", None, None, "ZAHB models; mu0 16.17", False, "E(B-V) 0.016", "VandenBerg et al. 2024 (ZAHB models)", "Table Summary l.2098", True),
    D(16.15, "mu0", 0.02, 0.07, "BaSTI+DSED multi-band isochrone fit", False, "E(B-V) 0.017 fitted", "Gontcharov et al. 2024, RAA 24, 065014, arXiv:2404.14797", "Table estimates l.961", True,
      "(m-M)_V 16.21 +- 0.05 +- 0.08; D 16.99 +- 0.06 +- 0.56 kpc"),
    D(16.20, "mu0", 0.04, None, "BaSTI+DSED isochrone refit", False, "E(B-V) 0.026 fitted", "Gontcharov et al. 2026, Paper VIII, arXiv:2605.28505", "Table estimates l.304", True, "DMV 16.29 +- 0.03"),
    D(16.32, "DM_F814W", None, None, "DSEP isochrone fit; mu606 16.341, mu0 16.28", False, "E(6-8) 0.021 fitted", "Dotter et al. 2010, ApJ 708, 698, arXiv:0911.2469", "Table age l.1203", True),
    D(16.25, "mu0", 0.035, None, "Bayesian full-CMD DSED fit (D 17.82 +- 0.29 kpc)", False, "A_V 0.02 fitted", "Valcin et al. 2020, JCAP 12, 002, arXiv:2007.06594", "appendix l.819", True),
    D(16.22, "mu0", 0.026, None, "DSED Bayesian fit with BV21 distance prior (D 17.534 +- 0.209)", False, "E(B-V) 0.025 fitted", "Valcin et al. 2025, arXiv:2503.19481", "table l.1267", True, "= BV21 prior"),
    D(16.235, "(m-M)_V", 0.008, None, "BASE-9 Bayesian DSED; mu0 16.17", False, "A_V 0.068 fitted", "Wagner-Kaiser et al. 2017, MNRAS 468, 1038, arXiv:1702.08856", "ACS_GCs.tex l.386 (commented out)", False),
    D(16.16, "mu0", None, None, "BaSTI-IAC visual fit on a 16.08/16.12/16.16 grid", False, "E(B-V) 0.0149", "Nikitha et al. 2022, arXiv:2205.13839", "l.255, 329", True),
    D(16.25, "mu606", 0.04, None, "DSEP MC sCMD 2D KS (Ying); mu0 16.22", False, "E68 0.01 fitted", "Ying et al. 2025, ApJ 987, 52, arXiv:2505.02969", "Table 7 l.483", True),
    D(16.23, "(m-M)_V", None, None, "compilation; mu0 16.20", False, "E(B-V) 0.01", "Harris 1996 (2010 edition)", "mwgc.dat l.280", True, "R_sun 17.4 kpc"),
]

reddenings = [
    R(0.0174, 0.0005, "SFD98", "IRSA DUST, ref pixel at centre (ACS field mean 0.0172 +- 0.0003)", True, "Schlegel, Finkbeiner & Davis 1998 via IRSA (queried 2026-12-10)",
      "dl/ngc5053/irsa_center/center_r5.xml; sfd_2deg.fits", True),
    R(0.0149, 0.0005, "SF11", "IRSA DUST SandF (0.86 x SFD), ACS field mean 0.0148", True, "Schlafly & Finkbeiner 2011 via IRSA", "center_r5.xml", True),
    R(0.01, None, "Harris (Johnson-like, compilation)", "compilation", True, "Harris 1996 (2010 edition)", "mwgc.dat l.280", True),
    R(0.017, None, "SFD98", "dust map", True, "VandenBerg et al. 2013", "Fig. 11; text l.284", True),
    R(0.016, 0.001, "dust maps (SF11-type)", "dust maps, adopted 0.016", True, "VandenBerg et al. 2024", "Table Summary l.2098", True),
    R(0.015, None, "SF11", "map", True, "Chun et al. 2020, arXiv:2008.10410", "ms.tex l.627", True),
    R(0.02, None, "Dutra & Bica 2000 FIR (SFD-like)", "FIR map", True, "O'Malley et al. 2017; Chaboyer et al. 2017", "l.272; l.532", True),
    R(0.018, None, "unknown", "Nemec 2004 (not read)", True, "Nemec 2004 via Arellano Ferro 2010 l.530", "AF2010 l.530", False, "Sbordone 2015 quotes 0.017"),
    R(0.04, None, "unknown", "literature (Lauchner et al. 2006)", True, "Boberg et al. 2015 (adopted)", "l.381", True, "outlier; Harris 1996 older version also 0.04"),
    R(0.017, 0.011, "model Johnson", "BaSTI+DSED isochrone fit (stat 0.004, sys 0.010)", False, "Gontcharov et al. 2024", "Table l.977", True),
    R(0.026, 0.010, "model Johnson", "isochrone fit", False, "Gontcharov et al. 2026", "l.304", True),
    R(0.020, None, "E(F606W-F814W)=0.021 / 1.06", "DSEP isochrone fit", False, "Dotter et al. 2010", "l.1203", True, "E68 0.021"),
    R(0.006, 0.003, "A_V/3.1", "Bayesian CMD fit A_V 0.02 +- 0.01", False, "Valcin et al. 2020", "l.819", True),
    R(0.025, 0.013, "model", "Bayesian CMD fit, prior Dotter 2010 sigma 0.02", False, "Valcin et al. 2025", "l.1267", True),
    R(0.0094, 0.0094, "E68/1.06", "sCMD 2D KS (E68 0.01 +- 0.01)", False, "Ying et al. 2025", "Table 7 l.483", True),
]

ages = [
    A(13.14, 0.54, None, "13.14 +- 0.54", -2.31, "mu606 16.25 +- 0.04 (fitted)", "E68 0.01 +- 0.01 (fitted)", "sCMD 2D KS, box mu 16.1-16.4, E 0-0.03",
      "DSEP Monte Carlo isochrones", "HST ACS GCS F606W/F814W", "Ying+2025", "Ying et al. 2025, ApJ 987, 52, arXiv:2505.02969", "Table 7 l.483",
      True, "absolute", True, "audit F03: his own 2D-KS output file gives ~11.9-12.0 Gyr"),
    A(12.25, 0.38, None, "12.25 +- 0.38 (range 12.25-12.50)", -2.30, "(m-M)_F606W 16.25 (ZAHB)", "E(B-V) 0.017 (SFD)", "average of vertical and horizontal methods",
      "Victoria-Regina", "HST ACS GCS", "VandenBerg+2013", "VandenBerg et al. 2013, ApJ 775, 134, arXiv:1308.2257", "Table 2 l.4961; Fig. 11", True, "absolute", True),
    A(12.70, 0.11, 0.8, "12.70 +- 0.11 (stat) +- 0.8 (sys); table average 12.70 +- 0.35 (BaSTI 12.60 +- 0.22, DSED 12.80 +- 0.45)", -2.08,
      "mu0 16.15 +- 0.02 +- 0.07 (fitted)", "E(B-V) 0.017 +- 0.004 +- 0.010 (fitted)", "multi-band isochrone fitting (25 filters)", "BaSTI + DSED, [a/Fe] +0.4",
      "HST ACS + Gaia + ground", "Gontcharov+2024", "Gontcharov et al. 2024, RAA 24, 065014, arXiv:2404.14797", "abstract l.75; Table estimates l.945", True, "absolute", True),
    A(12.42, 0.50, None, "12.42 +- 0.50 (total)", -2.22, "mu0 16.20 +- 0.04", "E(B-V) 0.026 +- 0.010", "isochrone refit with variable-star identification",
      "BaSTI + DSED", "HST/Gaia/ground", "Gontcharov+2026", "Gontcharov et al. 2026, Paper VIII, arXiv:2605.28505", "Table estimates l.304", False, "absolute", True),
    A(13.50, 0.75, None, "13.50 +- 0.75", -2.40, "DM_F814W 16.32 (fitted)", "E(6-8) 0.021 (fitted)", "isochrone fit MS-SGB-RGB", "DSEP ([a/Fe] 0.2)",
      "HST ACS GCS", "Dotter+2010", "Dotter et al. 2010, ApJ 708, 698, arXiv:0911.2469", "Table age l.1203", False, "absolute", True),
    A(12.16, 0.51, None, "normalized 0.95 +- 0.04 (D07 ZW), 0.96 +- 0.04 (D07 CG); x 12.80 +- 0.17 Gyr -> 12.16 / 12.29", -1.88,
      "relative (M_606^TO 3.69 +- 0.05)", "-", "relative MSTO", "D07 (DSEP), P04, B94, G00", "HST ACS GCS", "Marin-Franch+2009",
      "Marin-Franch et al. 2009, ApJ 694, 1498, arXiv:0812.4541", "Table GCages l.1617", False, "relative; absolute via D07 12.80", True, "[Fe/H] is [M/H]_ZW"),
    A(12.29, 0.5, None, "12.29 (typical +-0.5)", -1.98, "-", "-", "MF09 D07_CG x 12.8 Gyr", "DSEP", "ACS GCS", "Forbes&Bridges2010",
      "Forbes & Bridges 2010, MNRAS 404, 1203, arXiv:1001.4289", "Table l.787", False, "absolute (scaled relative)", True),
    A(12.68, 0.47, None, "mean 12.68 +- 0.47", -2.23, "-", "-", "compilation of FB10, D10/D11, VdB13", "-", "-", "Kruijssen+2019",
      "Kruijssen et al. 2019, MNRAS 486, 3180, arXiv:1806.05680", "Table l.512", False, "absolute (compiled)", True),
    A(13.493, 0.021, None, "13.493 +0.006/-0.021 (log age 10.130)", -2.27, "(m-M)_V 16.235 (fitted)", "A_V 0.068 (fitted)", "BASE-9 Bayesian", "DSED, Y 0.324",
      "HST ACS GCS", "Wagner-Kaiser+2017", "Wagner-Kaiser et al. 2017, MNRAS 468, 1038, arXiv:1702.08856", "ACS_GCs.tex l.386 (commented out)", False, "absolute", False,
      "row commented out in arXiv source; journal online table not read"),
    A(13.84, 0.58, None, "13.84 +0.50/-0.58", -2.33, "D 17.82 +- 0.29 kpc (fitted)", "A_V 0.02 +- 0.01 (fitted)", "Bayesian full-CMD", "DSED, [a/Fe] 0.16",
      "HST ACS GCS", "Valcin+2020", "Valcin et al. 2020, JCAP 12, 002, arXiv:2007.06594", "appendix l.819", False, "absolute", True),
    A(12.624, 0.768, None, "12.624 +- 0.768", -2.264, "D 17.534 +- 0.209 kpc (BV21 Gaussian prior)", "E(B-V) 0.025 +- 0.013 (fitted)", "hierarchical Bayesian",
      "DSED, Y 0.277, [a/Fe] 0.34", "HST ACS GCS", "Valcin+2025", "Valcin et al. 2025, arXiv:2503.19481", "table l.1267", False, "absolute", True),
    A(13.2, 1.3, None, "13.2 +- 1.3 (pi10 combined); pi12 13.0 +- 1.3", -2.30, "MSF (m-M)_V 16.31 +- 0.10", "E(B-V)_FIR 0.02", "MS-fitting distance + SGB luminosity age",
      "own MC isochrones (ISO-P, ISO-VC)", "HST ACS GCS + parallax subdwarfs", "O'Malley+2017", "O'Malley, Gilligan & Chaboyer 2017, ApJ 838, 162, arXiv:1703.01915",
      "Tables l.319, l.360", False, "absolute", True),
    A(12.3, 1.2, None, "12.3 +- 1.2 (combined = ISO-V; ISO-P 10.2 +- 1.2)", -2.25, "MSF (m-M)_F606W 16.47 +- 0.10", "E(B-V)_FIR 0.02", "HST-parallax MS fitting + SGB age",
      "DSEP MC isochrones", "HST ACS GCS + HST-parallax subdwarfs", "Chaboyer+2017", "Chaboyer et al. 2017, ApJ 835, 152", "Table table:HSTresults l.576", False, "absolute", True),
    A(12.5, 2.0, None, "12.5 +- 2.0", -2.012, "mu0 16.12 (RR Lyrae)", "E(B-V) 0.018", "TO alignment of isochrones", "VandenBerg, Bergbusch & Dowler 2006",
      "ground V, I (IAO 2 m)", "ArellanoFerro+2010", "Arellano Ferro et al. 2010, MNRAS 402, 226, arXiv:0910.2068", "l.1199-1230", False, "absolute (coarse)", True),
    A(12.5, 2.0, None, "~12.5 +- 2.0", -1.9, "16.16 (grid)", "E(B-V) 0.0149", "visual isochrone fit", "BaSTI-IAC [a/Fe] +0.4, Y 0.247", "Gaia (+AstroSat UVIT)",
      "Nikitha+2022", "Nikitha et al. 2022, arXiv:2205.13839", "l.255, 329", False, "absolute (coarse)", True),
    A(10.8, 0.9, None, "10.8 +- 0.9 (CG97 and ZW84 scales)", -1.98, "relative", "-", "vertical/horizontal methods", "own models", "ground VI (Rosenberg+1999)",
      "Salaris&Weiss2002", "Salaris & Weiss 2002, A&A 388, 492", "Table l.422", False, "absolute (homogeneous)", True),
    A(12.3, 0.7, None, "12.3 +- 0.7 (-0.9 +- 0.07 vs a 13.2 Gyr coeval group)", None, "relative", "-", "relative vertical/horizontal", "-", "ground VI",
      "Rosenberg+1999", "Rosenberg et al. 1999, AJ 118, 2306 (via AF2010)", "AF2010 l.1236-1240", False, "relative on a 13.2 Gyr scale", False),
    A(13.27, 1.68, None, "13.27 +- 1.68 (strict)", -2.23, "mu606 16.258 +- 0.106", "E68 0.007", "sCMD 2D KS, posterior strict", "W emulator (DSEP MC)", "HST ACS (Ying's star list)",
      "this work (W)", "ying8_W14v7/fits/NGC5053_refined/posterior_strict/posterior_summary.csv", "CONTEXT table", False, "absolute", True, "our own fit, for comparison"),
]

composition = [
    dict(feh=-2.26, alpha_fe=None, method="UVES high-res, 1 giant ([FeII/H] +- 0.10); alpha-enhanced like halo", source="Sbordone et al. 2015, A&A 579, A104, arXiv:1505.01487", where="abstract l.153, l.643", verified_in_original=True),
    dict(feh=-2.45, alpha_fe=None, method="WIYN/Hydra medium-res, 15 stars, sigma 0.04; [Ca/Fe], [Ti/Fe] enhanced", source="Boberg et al. 2015, arXiv:1504.01791", where="l.62, 950", verified_in_original=True),
    dict(feh=-2.17, alpha_fe=None, method="IGRINS NIR high-res, 21 stars (+- 0.07)", source="Chun et al. 2020, arXiv:2008.10410", where="l.739-740", verified_in_original=True),
    dict(feh=None, alpha_fe=0.2, method="APOGEE BACCHUS mean [Mg/Fe] ~0.2 (adopts [Fe/H] -2.27)", source="Tang et al. 2018, arXiv:1801.08265", where="l.538", verified_in_original=True),
    dict(feh=-2.057, alpha_fe=None, method="APOGEE DR16, scatter 0.095", source="Meszaros et al. 2020, MNRAS 492, 1641", where="VizieR table3 row 10", verified_in_original=True),
    dict(feh=-2.30, alpha_fe=None, method="Carretta et al. 2009 scale (+- 0.08)", source="Carretta et al. 2009 (via Gontcharov 2024)", where="Gontcharov 2024 Table properties l.158", verified_in_original=False),
    dict(feh=-2.21, alpha_fe=None, method="spectroscopic (+- 0.03)", source="Jurcsik et al. 2023 (via Gontcharov 2024)", where="Gontcharov 2024 Table properties l.160", verified_in_original=False),
    dict(feh=-2.27, alpha_fe=None, method="compilation", source="Harris 1996 (2010 edition)", where="mwgc.dat l.280", verified_in_original=True),
    dict(feh=-2.25, alpha_fe=0.35, method="Ying 2025 Table 4 priors N(-2.25, 0.12), N(0.35, 0.11)", source="Ying et al. 2025, arXiv:2505.02969", where="main.tex l.185-190", verified_in_original=True),
]

recommended = dict(
    mu0=16.15, mu0_sd=0.08, ebv=0.015, ebv_sd=0.004, mu606=16.19, E68=0.016,
    box_proposal="Gaussian: mu0 = mu606 - 2.68 E68 ~ N(16.15, 0.08); E68 ~ N(0.016, 0.005) truncated at 0. Flat box (+-2.5 sd): "
                 "mu606 15.99-16.39, E68 0.000-0.030. Needs new grid runs for mu606 15.99-16.10 (current grid 16.10-16.40).",
    rationale="Isochrone-independent families: RR Lyrae PL/Fourier 16.12 (9 values, sd 0.04), Lengen+2026 Gaia Wesenheit 15.94, "
              "subdwarf MSF 16.31, Cerny+2020 HB-DEB 16.19; weighted 16.13 +- 0.08 (inflated), without Lengen 16.20 +- 0.06; centre "
              "between. BV21 16.220 +- 0.029 not used as prior: 3 of its 19 inputs are M53 values copied in error (+0.023), half the rest "
              "CMD/ZAHB fits. E(B-V): SF11 0.0149 over the ACS field (SFD 0.0174), Harris 0.01, VdB24 0.016; differential reddening "
              "negligible (Legnardi+2023 sigma A814 0.004). mu606 = 16.15 + 2.84 x 0.015; E68 = 1.06 x 0.015. Reweighting our W strict "
              "posterior with N(16.15, 0.08) gives 14.4 +- 1.4 Gyr (vs 13.3 production), a lower limit because mu606 < 16.10 was never computed.")

bib = {
    "Ying+2025": "Ying, Chaboyer, Boylan-Kolchin, Weisz & Goebel-Bain 2025, ApJ 987, 52, arXiv:2505.02969",
    "BV21": "Baumgardt & Vasiliev 2021, MNRAS 505, 5957, arXiv:2105.09526",
    "VB21": "Vasiliev & Baumgardt 2021, MNRAS 505, 5978, arXiv:2102.09568",
    "Lengen+2026": "Lengen, Anderson, Cruz Reyes et al. 2026, A&A 706, A87, arXiv:2509.16331",
    "ArellanoFerro+2010": "Arellano Ferro, Giridhar & Bramich 2010, MNRAS 402, 226, arXiv:0910.2068",
    "ArellanoFerro+2011": "Arellano Ferro et al. 2011, MNRAS 416, 2265, arXiv:1106.1880 (M53; no NGC 5053 distance)",
    "ArellanoFerro2024": "Arellano Ferro 2024, Proc. IAU Symp. 376, arXiv:2306.01175",
    "Dekany&Kovacs2009": "Dekany & Kovacs 2009, A&A 507, 803, arXiv:0909.0472 (M53; no NGC 5053 distance)",
    "Bhardwaj+2021": "Bhardwaj et al. 2021, ApJ 909, 200, arXiv:2012.13495 (M53; no NGC 5053 distance)",
    "Hernitschek+2019": "Hernitschek et al. 2019, ApJ 871, 49, arXiv:1811.10808",
    "Li+2023": "Li, X.-Y. et al. 2023, ApJ 944, 88, arXiv:2206.07668",
    "Muraveva+2025": "Muraveva et al. 2025, arXiv:2407.05815 (journal ref. not verified)",
    "Cerny+2020": "Cerny, Freedman, Madore et al. 2020, arXiv:2012.09701",
    "Chaboyer+2017": "Chaboyer et al. 2017, ApJ 835, 152 (arXiv id not checked)",
    "O'Malley+2017": "O'Malley, Gilligan & Chaboyer 2017, ApJ 838, 162, arXiv:1703.01915",
    "Gontcharov+2024": "Gontcharov, Savchenko, Marchuk et al. 2024, RAA 24, 065014, arXiv:2404.14797",
    "Gontcharov+2026": "Gontcharov et al. 2026, Isochrone fitting VIII (27 clusters), arXiv:2605.28505",
    "VandenBerg+2013": "VandenBerg, Brogaard, Leaman & Casagrande 2013, ApJ 775, 134, arXiv:1308.2257",
    "VandenBerg+2024": "VandenBerg et al. 2024, ZAHB models (arXiv source in dl/ngc4147/vdb2024zahb; journal ref. not verified)",
    "Dotter+2010": "Dotter et al. 2010, ApJ 708, 698, arXiv:0911.2469",
    "Marin-Franch+2009": "Marin-Franch et al. 2009, ApJ 694, 1498, arXiv:0812.4541",
    "Forbes&Bridges2010": "Forbes & Bridges 2010, MNRAS 404, 1203, arXiv:1001.4289",
    "Kruijssen+2019": "Kruijssen et al. 2019, MNRAS 486, 3180, arXiv:1806.05680",
    "Wagner-Kaiser+2017": "Wagner-Kaiser et al. 2017, MNRAS 468, 1038, arXiv:1702.08856",
    "Valcin+2020": "Valcin et al. 2020, JCAP 12, 002, arXiv:2007.06594",
    "Valcin+2025": "Valcin et al. 2025, arXiv:2503.19481",
    "Salaris&Weiss2002": "Salaris & Weiss 2002, A&A 388, 492",
    "Rosenberg+1999": "Rosenberg, Saviane, Piotto & Aparicio 1999, AJ 118, 2306 (not read)",
    "De Angeli+2005": "De Angeli et al. 2005, AJ 130, 116, astro-ph/0503594",
    "Nikitha+2022": "Nikitha et al. 2022, MNRAS, arXiv:2205.13839",
    "Legnardi+2023": "Legnardi et al. 2023, MNRAS 522, 367, arXiv:2304.05076",
    "Bonatto+2013": "Bonatto, Campos & Kepler 2013, MNRAS 435, 263, arXiv:1307.3935",
    "SFD98": "Schlegel, Finkbeiner & Davis 1998, ApJ 500, 525",
    "SF11": "Schlafly & Finkbeiner 2011, ApJ 737, 103",
    "Harris2010": "Harris 1996, AJ 112, 1487 (2010 edition)",
    "Sbordone+2015": "Sbordone et al. 2015, A&A 579, A104, arXiv:1505.01487",
    "Boberg+2015": "Boberg et al. 2015, ApJ, arXiv:1504.01791 (volume not verified)",
    "Chun+2020": "Chun et al. 2020, arXiv:2008.10410",
    "Tang+2018": "Tang et al. 2018, arXiv:1801.08265",
    "Meszaros+2020": "Meszaros et al. 2020, MNRAS 492, 1641 (VizieR)",
    "Nemec2004": "Nemec 2004, AJ 127, 2185 (not readable)",
}

doc = {"cluster": "NGC 5053", "names": ["NGC 5053"], "composition": composition, "distances": distances,
       "reddenings": reddenings,
       "differential_reddening": {"summary": "Negligible: Legnardi+2023 sigma_DeltaA_F814W = 0.004 +- 0.001, max range 0.015 (E68 sd ~0.002, "
                                             "range ~0.009); SFD flat to 0.0003 over the ACS field (6.1' resolution). Bonatto+2013 0.029 +- 0.011 is at their method's noise floor.",
                                  "sources": ["Legnardi et al. 2023, MNRAS 522, 367, arXiv:2304.05076, Table l.334",
                                              "Bonatto, Campos & Kepler 2013, MNRAS 435, 263, arXiv:1307.3935, Table l.396",
                                              "IRSA DUST SFD cutout (this work)"]},
       "ages": ages, "recommended": recommended, "bibliography": bib}
json.dump(doc, open(OUT, "w"), indent=1)
print("wrote", OUT, len(distances), len(reddenings), len(ages))
