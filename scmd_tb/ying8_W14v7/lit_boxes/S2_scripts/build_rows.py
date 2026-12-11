#!/usr/bin/env python3
"""Build the literature-age rows (S2_ages_table).

Inputs (read only): L1_*.json ... L9_*.json ("ages" lists), Ying et al. 2025 Table 7 (numbers typed from
audit/A3_distance_reddening_data/arxiv_src/x/main.tex l.453-508, identical in the published ApJ 987, 52), and
S2_our_fits.json (written by our_fits.py from the fit directories, as age_table.py reads them).
Output: ../lit_ages.csv and ../S2_rows.json (same rows; display cells used by lit_ages_table.py).
    build_rows.py"""
import csv
import glob
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cells import clean, meth  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LB = os.path.dirname(HERE)
YING_REF = "Ying, Chaboyer, Boylan-Kolchin, Weisz & Goebel-Bain 2025, ApJ 987, 52, arXiv:2505.02969"
YING_WHERE = "Table 7 (arXiv v1 main.tex l.{l}; identical in published ApJ 987, 52 p.11)"

CLUSTERS = ["M15", "M30", "M55", "NGC 4147", "NGC 5053", "NGC 5466", "47 Tuc", "NGC 6362", "NGC 6791"]
LFILE = {"NGC 4147": "L1", "NGC 6362": "L2", "M55": "L3", "M30": "L4", "NGC 5053": "L5", "NGC 5466": "L6",
         "M15": "L7", "47 Tuc": "L8", "NGC 6791": "L9"}
LABEL = {"M15": "NGC 7078 (M15)", "M30": "NGC 7099 (M30)", "M55": "NGC 6809 (M55)", "NGC 4147": "NGC 4147",
         "NGC 5053": "NGC 5053", "NGC 5466": "NGC 5466", "47 Tuc": "NGC 104 (47 Tuc)", "NGC 6362": "NGC 6362",
         "NGC 6791": "NGC 6791"}

# Ying 2025 Table 7 own rows: (cluster, method, age, err, feh, feh_err, mu, mu_err, E, E_err, main.tex line, note key)
YING = [
    ("M15", "2D KS", 13.39, 0.39, -2.30, 0.07, 15.49, 0.03, 0.08, 0.01, 455, "b"),
    ("M15", "Voronoi binning", 13.23, 0.51, -2.31, 0.09, 15.45, 0.03, 0.08, 0.01, 453, ""),
    ("M30", "2D KS", 12.57, 0.54, -2.20, 0.10, 14.81, 0.06, 0.03, 0.01, 464, ""),
    ("M30", "Voronoi binning", 12.62, 0.59, -2.23, 0.11, 14.82, 0.05, 0.03, 0.01, 462, ""),
    ("M55", "2D KS", 12.22, 0.56, -1.77, 0.09, 14.03, 0.05, 0.10, 0.01, 470, "d"),
    ("NGC 4147", "2D KS", 12.48, 0.54, -1.74, 0.10, 16.48, 0.03, 0.01, 0.01, 477, ""),
    ("NGC 5053", "2D KS", 13.14, 0.54, -2.31, 0.11, 16.25, 0.04, 0.01, 0.01, 483, "a"),
    ("NGC 5466", "2D KS", 11.82, 0.73, -1.93, 0.13, 16.14, 0.06, 0.02, 0.01, 490, ""),
    ("47 Tuc", "2D KS", 11.76, 0.76, -0.77, 0.03, 13.40, 0.05, 0.02, 0.01, 498, "b"),
    ("47 Tuc", "Voronoi binning", 11.89, 0.84, -0.78, 0.04, 13.37, 0.05, 0.02, 0.01, 496, ""),
    ("47 Tuc", "DEBs", 11.36, 0.81, -0.77, 0.05, None, None, None, None, 500, ""),
    ("NGC 6362", "2D KS", 11.61, 0.98, -1.09, 0.04, 14.69, 0.06, 0.06, 0.01, 506, ""),
    ("NGC 6362", "DEBs", 11.83, 0.52, -1.07, 0.05, None, None, None, None, 508, ""),
]
YING_NOTES = {
    "a": "Audit F03: this row is reproduced by his fiducial-line file NGC5053_chi2_simple_iso.csv; his complete 2D-KS "
         "file NGC5053_chi2_2dKS.csv gives 11.93 +- 0.53 Gyr, [Fe/H] -2.18, mu 16.337, E 0.008.",
    "b": "Audit F24 (47 Tuc) / F25 (M15): the published 2D-KS row cannot be reproduced from any 2D-KS output in his "
         "files (47 Tuc on-disk run ~13.3-13.5 Gyr with a non-paper set-up; M15 on-disk runs 14.2-14.8 or ~11.3 Gyr; "
         "replica of his code 13.2 Gyr).",
    "d": "Audit F06: held young by his E(V-I) >= 0.08 floor; his wide-box run gives 14.12 +- 1.61 Gyr.",
}
# Literature sources that Ying 2025 Table 7 cites, by cluster (checked against main.tex l.443-520 and the
# published table): reference keys as produced by refkey() below
T7_CITED = {"M15": {"Feuillet+2014", "VandenBerg+2013"}, "M30": {"Gontcharov+2024", "Kains+2013"},
            "M55": {"VandenBerg&Denissenkov2018", "Gontcharov+2023b"}, "NGC 4147": {"VandenBerg+2013"},
            "NGC 5053": {"VandenBerg+2013", "Gontcharov+2024"}, "NGC 5466": {"Gontcharov+2024", "VandenBerg+2013"},
            "47 Tuc": {"Brogaard+2017", "Simunovic+2023"},
            "NGC 6362": {"VandenBerg&Denissenkov2018", "Dotter+2010", "Gontcharov+2023a"}}

# reference-key fixes: (L file, index) -> key  (Gontcharov paper IV = 2023a, paper V = 2023b, as Ying's bib;
# Wagner-Kaiser 2017a = MNRAS 468, 1038 single population, 2017b = two populations arXiv:1609.01527)
KEYFIX = {("L3", 2): "Gontcharov+2023b", ("L2", 4): "Gontcharov+2023a", ("L3", 8): "Wagner-Kaiser+2017b",
          ("L7", 13): "Wagner-Kaiser+2017b", ("L7", 12): "Wagner-Kaiser+2017a", ("L4", 18): "Aguado-Agelet+2025",
          ("L3", 17): "GASTAG2026",
          # F1_final (CRITIC fix 1): CARMA V (Aguado-Agelet+2026, arXiv:2608.27611), appended to the L files by F1_scripts/add_carma5.py
          ("L1", 14): "Aguado-Agelet+2026", ("L5", 18): "Aguado-Agelet+2026", ("L6", 19): "Aguado-Agelet+2026",
          ("L7", 19): "Aguado-Agelet+2026"}


def refkey(short, lf, i):
    if (lf, i) in KEYFIX:
        return KEYFIX[(lf, i)]
    k = re.sub(r"\s*\(.*\)$", "", short).strip()
    k = re.sub(r"\s+(sCMD|DEB|VRSS|Y2|BaSTI|TO|WD|GS98|EB|T6)$", "", k)
    for a, b in (("MarinFranch", "Marin-Franch"), ("ForbesBridges", "Forbes&Bridges"), ("WagnerKaiser", "Wagner-Kaiser"),
                 ("OMalley", "O'Malley"), ("SalarisWeiss", "Salaris&Weiss"), ("ArellanoFerro", "Arellano Ferro")):
        k = k.replace(a, b)
    if k == "Wagner-Kaiser+2017":
        k = "Wagner-Kaiser+2017a"
    return k


def refdisp(k):
    """'VandenBerg+2013' -> 'VandenBerg et al. 2013'; 'Forbes&Bridges2010' -> 'Forbes & Bridges 2010'."""
    if k == "GASTAG2026":
        return "GASTAG isochrones 2026"
    m = re.match(r"^(.*?)\+(\d{4}[ab]?)$", k)
    if m:
        return f"{m.group(1)} et al. {m.group(2)}"
    m = re.match(r"^(.*?)&(.*?)(\d{4}[ab]?)$", k)
    if m:
        return f"{m.group(1)} & {m.group(2)} {m.group(3)}"
    return k


def year(k):
    m = re.search(r"(\d{4})", k)
    return int(m.group(1)) if m else 0


def models_short(s):
    s = s or ""
    out = []
    if re.search(r"MC|Monte Carlo", s) and re.search(r"DSEP|DSED|isochrones|own", s) and "BASE" not in s:
        out.append("MC DSEP")
    elif re.search(r"DSE[PD]|Dartmouth|D07|BASE-9", s):
        out.append("DSEP")
    if re.search(r"Victoria|VandenBerg|\bVR\b|VRSS", s):
        out.append("VR")
    if "BaSTI" in s:
        out.append("BaSTI")
    if re.search(r"PARSEC|Girardi|Padova", s):
        out.append("PARSEC")
    if re.search(r"YREC|Y2|Yonsei", s):
        out.append("YY/YREC")
    if "MESA" in s:
        out.append("MESA")
    if "GASTAG" in s or "GARSTEC" in s:
        out.append("GARSTEC")
    if "Salaris" in s and "BaSTI" not in s:
        out.append("Salaris & Weiss")
    return "+".join(out)


def dist_disp(s):
    s = clean(s)
    if s in ("", "-", "relative", "relative MSTO", "NA", "none", "distance-free") or s.startswith(("Delta", "DeltaV", "relative")):
        return "—"
    s = re.split(r"\s+(=|->)\s+", s)[0]
    s = s.replace(" fitted", "").replace("MSF ", "").replace(" adopted", " (adopt.)")
    s = re.sub(r"^D(M)?_F814W", "(m-M)_814", s)
    s = re.sub(r"^DM_G", "(m-M)_G", s)
    s = re.sub(r"^DM\s", "(m-M) ", s)
    s = re.sub(r"^(D|d)\s", "d ", s)
    if re.match(r"^[\d.]+.*(kpc|pc)$", s):
        s = "d " + s
    return s


def red_disp(s, lf):
    s = clean(s)
    if s in ("", "-", "NA", "none"):
        return "—"
    s = s.replace(" fitted", "").replace(" nominal", "").replace(" adopted", " (adopt.)").replace(" for M-L", "")
    s = s.replace("E(6-8)", "E(606-814)").replace("_FIR", " FIR")
    s = re.sub(r",\s*R_V.*$", "", s)
    if lf == "L9" and re.match(r"^[\d(]", s):
        s = "E(B-V) " + s
    return s


def tex(s):
    """Plain cell text -> matplotlib text with mathtext for the moduli and extinctions."""
    if s is None:
        return ""
    reps = [("(m-M)_F606W", r"$(m-M)_{606}$"), ("(m-M)_606", r"$(m-M)_{606}$"), ("(m-M)_814", r"$(m-M)_{814}$"),
            ("(m-M)_V", r"$(m-M)_V$"), ("(m-M)_G", r"$(m-M)_G$"), ("(m-M)", r"$(m-M)$"), ("mu606", r"$\mu_{606}$"),
            ("mu0", r"$\mu_0$"), ("A_V", r"$A_V$"), ("A_G", r"$A_G$"), ("M_V", r"$M_V$")]
    for a, b in reps:
        s = s.replace(a, b)
    return s


# hand overrides of display cells / flags, keyed (L file, index); every number here is from the same L entry
OV = {
    ("L1", 1): dict(meth="ΔV(TO-HB) + CMD, ZAHB distance", dist="ZAHB distance", red="E(B-V) SFD/Harris"),
    ("L1", 3): dict(age_cell="11.90 ± 0.51 (0.93 × 12.8)", age=11.90, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L1", 4): dict(age_cell="11.39 ± 0.51 (0.89 × 12.8)", age=11.39, rel=True, png=False),
    ("L1", 5): dict(age_cell="11.39", rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L1", 6): dict(age_cell="norm. 1.03 ± 0.08 (ZW)", age=None, rel=True, meth="relative ΔV(TO-HB), normalized (no Gyr scale)"),
    ("L1", 10): dict(comp=True, meth="mean of FB10, D10, VdB13"),
    ("L1", 12): dict(age_cell="14 (visual)"),
    ("L2", 2): dict(meth="TO fit at HB-model distance, EB checks"),
    ("L2", 3): dict(dist="(m-M)_814 14.55"),
    ("L2", 5): dict(meth="isochrone refit, variables removed"),
    ("L2", 6): dict(age_cell="11.7 ± 0.2 ± 0.85", meth="DEB V40 mass-radius / mass-luminosity", dist="— (DEB)"),
    ("L2", 7): dict(meth="DEB V41 (possible 2nd population / higher Y)", dist="— (DEB)"),
    ("L2", 8): dict(age_cell="12.5 ± 0.75", meth="CMD fit (MS/TO weighted)"),
    ("L2", 9): dict(meth="ΔV(TO-HB) + CMD, ZAHB distance", dist="ZAHB distance", red="E(B-V) SFD/Harris"),
    ("L2", 10): dict(age_cell="11.8 (overlay)", meth="isochrone overlay, new BCs"),
    ("L2", 12): dict(age_cell="12.8 ± 1.0", meth="χ² isochrone fit (DSED; BaSTI no-diff. 14.3-14.8)"),
    ("L2", 19): dict(age_cell="13.57 ± 0.64 (1.06 × 12.8)", age=13.57, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L2", 20): dict(rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L2", 21): dict(comp=True, meth="mean of FB10, D10, VdB13"),
    ("L2", 22): dict(age_cell="norm. 0.91 ± 0.04 (ZW)", age=None, rel=True, meth="relative ΔV(TO-HB), normalized (no Gyr scale)"),
    ("L2", 23): dict(age_cell="11.0 ± 1.3 (CG)", meth="relative-to-absolute TO/HB method"),
    ("L2", 24): dict(png=False, age=None),
    ("L3", 1): dict(meth="TO fit at HB/RR-model distance"),
    ("L3", 5): dict(dist="ZAHB distance", red="E(B-V) SFD98"),
    ("L3", 9): dict(meth="MC isochrones, subdwarf MS fitting + SGB"),
    ("L3", 10): dict(meth="MC isochrones, HST-FGS subdwarf distance + SGB"),
    ("L3", 11): dict(age_cell="13.3–14.7 (range)", meth="DEB V54 mass-radius / mass-luminosity", dist="(m-M)_V 13.94 ± 0.05"),
    ("L3", 12): dict(meth="best-fit isochrone (HB mass-loss study)"),
    ("L3", 13): dict(age_cell="12.93 ± 0.51 (1.01 × 12.8)", age=12.93, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L3", 14): dict(age_cell="12.29", rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L3", 15): dict(age_cell="norm. 1.05 ± 0.12 (ZW)", age=None, rel=True, meth="relative ΔV(TO-HB), normalized (no Gyr scale)"),
    ("L3", 16): dict(age_cell="12.93 ± 0.51", comp=True, meth="mean of FB10, D10, VdB13"),
    ("L3", 17): dict(age_cell="13 (visual)", red="E(B-V) 0.11 (adopt.)"),
    ("L4", 3): dict(dist="mu0 14.60 (RR Lyrae)"),
    ("L4", 6): dict(meth="ΔV(TO-HB) / isochrone + ZAHB", dist="ZAHB distance", red="E(B-V) SFD98"),
    ("L4", 7): dict(age_cell="12.93 ± 0.51 (1.01 × 12.8)", age=12.93, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L4", 8): dict(age_cell="12.93", rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L4", 9): dict(age_cell="norm. 1.08 ± 0.06 (ZW)", age=None, rel=True, meth="relative ΔV(TO-HB), normalized (no Gyr scale)"),
    ("L4", 10): dict(age_cell="11.9 ± 1.4 (CG)", meth="relative-to-absolute TO/HB method"),
    ("L4", 11): dict(meth="M_V(TO) at Hipparcos-subdwarf distance"),
    ("L4", 12): dict(meth="MC isochrones, subdwarf MS fitting + SGB"),
    ("L4", 13): dict(meth="MC isochrones, HST-FGS subdwarf distance + SGB"),
    ("L4", 14): dict(meth="BASE-9 single population (at 13.5 Gyr grid ceiling)"),
    ("L4", 21): dict(age_cell="13.06 ± 0.52", comp=True, meth="mean of FB10, D10, VdB13"),
    ("L4", 22): dict(age_cell="16 ± 2"),
    ("L5", 1): dict(meth="mean of vertical and horizontal methods"),
    ("L5", 3): dict(meth="isochrone refit, variables removed"),
    ("L5", 5): dict(age_cell="12.16 ± 0.51 (0.95 × 12.8)", age=12.16, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L5", 6): dict(rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L5", 7): dict(age_cell="12.68 ± 0.47", comp=True, meth="mean of FB10, D10, VdB13"),
    ("L5", 11): dict(meth="MC isochrones, subdwarf MS fitting + SGB"),
    ("L5", 12): dict(meth="MC isochrones, HST-FGS subdwarf distance + SGB"),
    ("L5", 13): dict(dist="mu0 16.12 (RR Lyrae)"),
    ("L5", 14): dict(age_cell="~12.5 ± 2.0", dist="(m-M) 16.16"),
    ("L5", 15): dict(meth="relative-to-absolute TO/HB method"),
    ("L5", 16): dict(rel=True, meth="relative vertical/horizontal (13.2 Gyr scale)"),
    ("L6", 2): dict(meth="vertical method + ZAHB"),
    ("L6", 5): dict(age_cell="13.18 ± 0.64 (1.03 × 12.8)", age=13.18, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L6", 6): dict(rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L6", 7): dict(comp=True, meth="mean of FB10, D10, VdB13"),
    ("L6", 11): dict(meth="MC isochrones, subdwarf MS fitting + SGB"),
    ("L6", 12): dict(meth="MC isochrones, HST-FGS subdwarf distance + SGB"),
    ("L6", 13): dict(age_cell="12.2 ± 0.9 (CG)", meth="relative-to-absolute TO/HB method"),
    ("L6", 14): dict(rel=True, dist="—", meth="relative vertical/horizontal"),
    ("L6", 15): dict(age_cell="norm. 1.01 ± 0.06 (ZW)", age=None, rel=True, meth="relative ΔV(TO-HB), normalized (no Gyr scale)"),
    ("L6", 16): dict(age_cell="~12–13", meth="RGB/MS luminosity function"),
    ("L6", 17): dict(age_cell="12.0", dist="d 16.28 kpc"),
    ("L7", 3): dict(meth="ΔV(TO-HB) + CMD, ZAHB distance", dist="ZAHB distance", red="E(B-V) SFD98"),
    ("L7", 5): dict(age_cell="12.80 ± 0.51 (1.00 × 12.8)", age=12.80, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L7", 6): dict(rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L7", 7): dict(comp=True, meth="mean of FB10, D10, VdB13"),
    ("L7", 8): dict(age_cell="norm. 0.94 ± 0.08 (ZW)", age=None, rel=True, meth="relative ΔV(TO-HB), normalized (no Gyr scale)"),
    ("L7", 9): dict(age_cell="~12.5 ([O/Fe] 0.6)", meth="isochrone + ZAHB (TO needs 0.032 mag blue shift)"),
    ("L7", 12): dict(meth="BASE-9 single population (at 13.5 Gyr grid ceiling)"),
    ("L7", 16): dict(meth="MC isochrones, HST-FGS subdwarf distance + SGB"),
    ("L7", 17): dict(meth="MC isochrones, subdwarf MS fitting + SGB"),
    ("L7", 18): dict(meth="RR Lyrae M_V + models", dist="d 9.98 kpc (kinematic)"),
    ("L8", 4): dict(age_cell="11.8 (10.4–13.4)", meth="self-consistent isochrone fits to CMDs + DEB V69"),
    ("L8", 5): dict(age_cell="12.42 ± 0.05 ± 0.08"),
    ("L8", 6): dict(meth="DEB M-R (E32, V69) + CMD", dist="mu0 13.29 (EB); CMD fig. 13.224"),   # F1: CRITIC fix 7
    ("L8", 7): dict(meth="DEB V69 mass-luminosity-radius"),
    ("L8", 8): dict(age_cell="9.9 ± 0.7 (95%)"),
    ("L8", 9): dict(age_cell="~12.0"),
    ("L8", 14): dict(dist="(m-M)_V 13.35 (DEB)"),
    ("L8", 18): dict(age_cell="~12.5", meth="isochrone overlays + DEB M-R"),
    ("L8", 19): dict(age_cell="12.29 ± 0.90 (0.96 × 12.8)", age=12.29, rel=True, meth="relative MSTO ages (ZW scale) × D07 12.8 Gyr"),
    ("L8", 20): dict(rel=True, meth="MF09 (CG scale) × 12.8 Gyr"),
    ("L8", 25): dict(age_cell="11.43 +0.4/−0.2"),
    ("L8", 27): dict(age_cell="12.25–12.75"),
    ("L9", 0): dict(meth="sCMD 2D KS × DEB; OG isochrones, MC physics off per audit", dist="(m-M)_G 13.333 ± 0.058", red="E(B-V) 0.183 ± 0.024"),
    ("L9", 1): dict(meth="sCMD 2D KS only; OG isochrones", dist="(m-M)_G 13.337 ± 0.062", red="E(B-V) 0.182 ± 0.026"),
    ("L9", 2): dict(meth="DEBs V18, V20 only; OG isochrones"),
    ("L9", 3): dict(age_cell="8.3 ± 0.3 (+0.7 CNO)"),
    ("L9", 5): dict(age_cell="7.0 (superseded)"),
    ("L9", 11): dict(red="—", meth="grid asteroseismology (disputed, Brogaard+2021)"),
    ("L9", 12): dict(age_cell="8.0 +0.8/−0.6 (YY)"),
    ("L9", 13): dict(age_cell="9.5 ± 0.3 (no diffusion)"),
    ("L9", 14): dict(age_cell="8.5 (AGS09)"),
    ("L9", 15): dict(age_cell="8.0 (GS98)"),
    ("L9", 19): dict(age_cell="~8 (TO)"),
    ("L9", 20): dict(age_cell="~6 or ~4 (WD)", meth="WD cooling LF (superseded)"),
    ("L9", 21): dict(age_cell="~2.4 (WD)", meth="WD cooling sequence (superseded)", dist="(m-M)_606 13.44", red="E(606-814) 0.14"),
    ("L9", 22): dict(age_cell="~8 (WD)", meth="WD cooling with ²²Ne sedimentation", dist="(m-M)_606 13.44"),
    ("L9", 23): dict(age_cell="8.5–9 (WD)", meth="WD LF with ²²Ne distillation"),
    ("L9", 24): dict(age_cell="8.0"),
    ("L9", 25): dict(dist="(m-M) ~13.1"),
    ("L9", 26): dict(age_cell="6.31 (log t 9.80)", meth="ANN on Gaia DR2 (unreliable here)", dist="(m-M) 13.13"),
    ("L9", 27): dict(age_cell="3.8 (log t 9.58)", meth="NN on Gaia DR3 CMD (unreliable here)", dist="(m-M) 13.13"),
    ("L9", 28): dict(age_cell="7.23 ± 0.62 (log t 9.859)"),
    ("L9", 29): dict(age_cell="4.42 (log t 9.645)", meth="isochrone fit (photometry above TO)"),
    ("L9", 30): dict(age_cell="12"), ("L9", 31): dict(age_cell="9"), ("L9", 32): dict(age_cell="8"),
    ("L9", 34): dict(age_cell="10 ± 0.5"), ("L9", 35): dict(age_cell="10"), ("L9", 36): dict(age_cell="7.2"),
}

rows = []
for cl in CLUSTERS:
    lf = LFILE[cl]
    # 1. Ying 2025 Table 7 rows (2D KS, Voronoi, DEB)
    for (c, m, a, e, f, fe, mu, mue, E, Ee, line, nk) in YING:
        if c != cl:
            continue
        rows.append(dict(
            cluster=cl, group="ying", age=a, errors_as_published=f"± {e:.2f}", feh=f,
            distance_modulus=("NA" if mu is None else f"mu606 {mu:.2f} ± {mue:.2f} (apparent F606W, fitted)"),
            reddening=("NA" if E is None else f"E68 {E:.2f} ± {Ee:.2f} (E(F606W-F814W), fitted; labelled E(V-I))"),
            method=f"sCMD {m}" if m != "DEBs" else "DEB mass-luminosity-radius fit", models="DSEP Monte Carlo isochrones",
            data=("HST ACS GCS F606W/F814W" if m != "DEBs" else
                  ("DEBs E32, V69 (Thompson+2020)" if cl == "47 Tuc" else "DEBs V40, V41 (Kaluzny+2015)")),
            short_ref="Ying+2025", in_ying2025_table7=True, absolute_relative="absolute",
            notes=YING_NOTES.get(nk, ""), source=YING_REF, where=YING_WHERE.format(l=line), verified_in_original=True,
            year=2025, refkey="Ying+2025", in_png=True,
            disp_age=f"{a:.2f} ± {e:.2f}", disp_feh=f"{f:+.2f} ± {fe:.2f}".replace("+-", "-"),
            disp_dist=("NA" if mu is None else f"{mu:.2f} ± {mue:.2f}"),
            disp_red=("NA" if E is None else f"{E:.2f} ± {Ee:.2f}"),
            disp_meth=f"Ying et al. 2025: {m}", mark=nk))
    # 2. our fits
    for r in json.load(open(f"{LB}/S2_our_fits.json")):
        if r["cluster"] != cl:
            continue
        a, s = r["age"]
        mock = r.get("mock", False)
        lab = f"{r['model']} ({r['nsets']} sets)"
        if mock:
            rows.append(dict(
                cluster=cl, group="ours_mock", age=round(a, 2), errors_as_published=f"± {s:.2f} (posterior sd)", feh=None,
                distance_modulus="(apparent G; mock)", reddening="E(B-V) (mock)", method="sCMD 2D KS, strict posterior, "
                "fit of the DSEP 8.3 Gyr mock CMD (mock-recovery test, not the real stars)", models=r["model"],
                data="DSEP mock CMD (input 8.3 Gyr, DM 13.28, E(B-V) 0.20)", short_ref="this work (mock)",
                in_ying2025_table7=False, absolute_relative="mock recovery", notes=r["note"], source=r["grid"],
                where="Age (Gyr) line of scmd_6way_comparison.txt (as age_table.py)", verified_in_original=True,
                year=2026, refkey="", in_png=True, disp_age=f"{a:.2f} ± {s:.2f}", disp_feh="", disp_dist="—",
                disp_red="—", disp_meth=f"Ours, mock CMD (input 8.3): {lab}", mark="m"))
            continue
        f, fs = r["feh"]
        mu, mus = r["dm"]
        E, Es = r["ebv"]
        corner = (cl in ("M30", "M55")) or (cl == "M15" and r["model"] == "W v1.4")
        note = ("Audit F01/F06: box-corner / age-ceiling fit (weight piles at the mu bottom and the grid age top); "
                "not a measurement." if corner else "")
        if r["model"].startswith("Ying's"):
            note = (note + " " if note else "") + "Ying's isochrones in our pipeline (one-change test)."
        box = {"strict_yingbox": "Ying Table 4 box", "strict_D17": "D17 box (mu <= 13.45)"}.get(r["variant"], "whole grid")
        rows.append(dict(
            cluster=cl, group="ours", age=round(a, 2), errors_as_published=f"± {s:.2f} (posterior sd)", feh=round(f, 2),
            distance_modulus=f"mu606 {mu:.2f} ± {mus:.2f} (apparent F606W, posterior)",
            reddening=f"E68 {E:.3f} ± {Es:.3f} (E(F606W-F814W), posterior)",
            method=f"sCMD 2D KS, strict posterior ({r['variant']}; {box})", models=r["model"],
            data="HST ACS GCS F606W/F814W", short_ref=f"this work ({r['model']})", in_ying2025_table7=False,
            absolute_relative="absolute", notes=note,
            source=f"{r['grid']}/posterior_{r['variant']}/posterior_summary.csv", where="age/feh/dm/ebv rows (mean, std)",
            verified_in_original=True, year=2026, refkey="", in_png=True,
            disp_age=f"{a:.2f} ± {s:.2f}", disp_feh=f"{f:.2f} ± {fs:.2f}", disp_dist=f"{mu:.2f} ± {mus:.2f}",
            disp_red=f"{E:.3f} ± {Es:.3f}", disp_meth=f"Ours: {lab}", mark=("e" if corner else "")))
    # 3. literature (L agent lists), excluding Ying's and our own rows (taken from the originals above)
    d = json.load(open(glob.glob(f"{LB}/{lf}_*.json")[0]))
    lit = []
    for i, a in enumerate(d["ages"]):
        if a["short_ref"].startswith(("Ying", "this work")):
            continue
        ov = OV.get((lf, i), {})
        k = refkey(a["short_ref"], lf, i)
        ar = str(a["absolute_or_relative"])
        rel = ov.get("rel", ar.startswith("relative") or "scaled" in ar)
        comp = ov.get("comp", "compil" in ar)
        t7 = k in T7_CITED.get(cl, set())
        age_cell = ov.get("age_cell", clean(a["err_text"]).replace(" Gyr", ""))
        age = ov.get("age", a["age"])
        mk = ("†" if t7 else "") + ("*" if rel else "") + ("c" if comp else "") + ("" if a["verified_in_original"] else "u")
        msh = models_short(a["models"])
        mdisp = ov.get("meth", meth(a["method"]))
        if msh and msh not in mdisp and msh != "Salaris & Weiss" and k != "Dufresne+2026":
            mdisp = f"{mdisp}; {msh}"
        notes = a["notes"] or ""
        if t7 != bool(a["in_ying2025_table7"]):
            notes += f" [S2: in_ying2025_table7 recomputed from Table 7 = {t7}; L agent had {a['in_ying2025_table7']}]"
        lit.append(dict(
            cluster=cl, group="lit", age=age, errors_as_published=a["err_text"], feh=a["feh"],
            distance_modulus=a["distance"], reddening=a["reddening"], method=a["method"], models=a["models"],
            data=a["data"], short_ref=k, in_ying2025_table7=t7,
            absolute_relative=("compilation" if comp else ("relative (scaled)" if rel else ar)), notes=notes.strip(),
            source=a["source"], where=f"{a['where']} [{lf} ages[{i}]]", verified_in_original=a["verified_in_original"],
            year=year(k), refkey=k, in_png=ov.get("png", True),
            disp_age=age_cell, disp_feh=("" if a["feh"] is None else f"{float(a['feh']):.2f}"),
            disp_dist=ov.get("dist", dist_disp(a["distance"])), disp_red=ov.get("red", red_disp(a["reddening"], lf)),
            disp_meth=f"{mdisp} ({refdisp(k)})", mark=mk))
    lit.sort(key=lambda r: (r["year"], r["refkey"]))
    if cl == "NGC 6791":   # this group's real-data paper first (before our mock rows), as Ying's rows elsewhere
        paper = [r for r in lit if r["refkey"] == "Dufresne+2026"]
        for r in paper:
            r["group"] = "ours_paper"
            r["mark"] = (r["mark"] or "") + "g"     # F1 (CRITIC fix 7): the paper writes (m-M)_V; shown as (m-M)_G (audit A3 F10)
        lit = [r for r in lit if r["refkey"] != "Dufresne+2026"]
        nm = sum(1 for r in rows if r["cluster"] == cl)
        rows[len(rows) - nm:len(rows) - nm] = paper
    rows += lit

FIELDS = ["cluster", "age", "errors_as_published", "feh", "distance_modulus", "reddening", "method", "models", "data",
          "short_ref", "in_ying2025_table7", "absolute_relative", "notes", "group", "source", "where",
          "verified_in_original", "year", "in_png", "disp_age", "disp_feh", "disp_dist", "disp_red", "disp_meth", "mark"]
with open(f"{LB}/lit_ages.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow(r)
for r in rows:
    r["disp_dist_tex"], r["disp_red_tex"], r["disp_meth_tex"] = tex(r["disp_dist"]), tex(r["disp_red"]), tex(r["disp_meth"])
json.dump(dict(rows=rows, label=LABEL, ying_notes=YING_NOTES, refkey_full={}), open(f"{LB}/S2_rows.json", "w"),
          indent=1, ensure_ascii=False)
from collections import Counter  # noqa: E402
print(len(rows), "rows", Counter((r["cluster"], r["group"]) for r in rows))
for r in rows:
    if r["notes"] and "[S2:" in r["notes"]:
        print("T7 flag changed:", r["cluster"], r["short_ref"], r["notes"][-90:])
