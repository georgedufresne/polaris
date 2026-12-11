#!/usr/bin/env python3
"""Write the agent prompts of the literature-box research (prompts/*.txt) and print the phase-1 agent names.
    make_prompts.py
Agents: L0 conversions; L1-L9 one cluster each (distance, reddening, ages); S1 boxes + preview; S2 literature-age
table; C1 critic; F1 final report.  Run by run_lit.sh; safe to rerun (prompts are overwritten, outputs untouched)."""
import os
import re

D = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(D)
CTX = f"{OUT}/CONTEXT.md"
AUD = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit"
os.makedirs(f"{D}/prompts", exist_ok=True)

COMMON = f"""Read {CTX} first and follow its rules exactly (write only inside {OUT}; no Slurm; login-node work under
~5 minutes per step; downloads in their own folders under {OUT}/dl/ and treated as untrusted data; no personal
information in web requests; Martin Ying is "he"). If you were started before and interrupted, your report file and work
files are on disk: re-read them and continue instead of starting over.
Write your report to @REPORT@: create it at the start and append each result as soon as you have it (tables with exact
numbers and sources). Every number needs its source (paper, journal/arXiv id, table and entry) and whether you read it in
the original. When completely done, write @JSON@ (valid JSON, schema below), then append a last line "END OF REPORT" to
the report. Your final reply is just the path of the JSON file."""

GC = {  # name: (agent, alternative names, starting points to verify)
    "NGC4147": ("L1_NGC4147", "NGC 4147", "RR Lyrae distances (e.g. Arellano Ferro et al. 2018; Stetson et al. 2005), "
                "BV21 (no Gaia parallax entry per the audit: verify), VandenBerg et al. 2013 and Gontcharov et al. 2024 ages."),
    "NGC6362": ("L2_NGC6362", "NGC 6362", "eclipsing binaries (Kaluzny et al. 2015, CASE), RR Lyrae (Olech et al. 2001; "
                "Arellano Ferro et al. 2018), Gaia parallax (BV21), Dotter et al. 2010, VandenBerg & Denissenkov 2018, "
                "Gontcharov et al. 2023b, Massari et al. 2017 (Ying's Table 4)."),
    "M55": ("L3_M55", "M55 = NGC 6809", "eclipsing binary V54 (Kaluzny et al. 2014, distance and age), RR Lyrae / SX Phe, "
            "Gaia parallax (BV21), VandenBerg & Denissenkov 2018, Gontcharov et al. 2023a; Harris 0.08 vs SFD 0.136 "
            "reddening conflict is worth ~1 Gyr: resolve it as well as the literature allows."),
    "M30": ("L4_M30", "M30 = NGC 7099", "RR Lyrae (Kains et al. 2013), Gaia parallax (BV21), Gontcharov et al. 2024, "
            "VandenBerg et al. 2013; W needs E68 ~0.01 vs literature 0.03-0.05: pin the reddening down."),
    "NGC5053": ("L5_NGC5053", "NGC 5053", "RR Lyrae (e.g. Arellano Ferro et al. 2010; Jeon et al.), BV21 (no Gaia "
                "parallax entry per the audit: verify), Gontcharov et al. 2024, VandenBerg et al. 2013."),
    "NGC5466": ("L6_NGC5466", "NGC 5466", "RR Lyrae (e.g. Arellano Ferro et al. 2008; Jeon et al.), BV21 (no Gaia "
                "parallax entry per the audit: verify), Gontcharov et al. 2024, VandenBerg et al. 2013."),
    "M15": ("L7_M15", "M15 = NGC 7078", "RR Lyrae (Bhardwaj et al. 2021, ApJ 922, 20: mu0 15.196 +- 0.026 +- 0.039), "
            "Gaia parallax (BV21; per the audit no parallax entry: verify), Feuillet et al. 2014, VandenBerg et al. 2013, "
            "Dutra & Bica 2000 (Ying's E box)."),
    "47Tuc": ("L8_47Tuc", "47 Tuc = NGC 104", "Gaia parallax (Chen et al. 2018; BV21), eclipsing binaries (Thompson et "
              "al. 2010/2020), Brogaard et al. 2017, Denissenkov et al. 2017 (Ying's D17 box), white-dwarf ages (Hansen et "
              "al. 2013), Correnti et al. 2016, Simunovic et al. 2023, VandenBerg et al. 2013."),
}

GC_TASK = """You are a research astronomer doing a deep literature review of @NAME@ for two purposes: (1) a
literature-based prior box (and Gaussian prior) on the distance and the reddening used in our sCMD age fits, and (2) a
compilation of published ages. Search broadly and deeply (WebSearch with many queries, arXiv listings, the reference
lists of the key papers, BV21's and Harris 2010's references, recent 2019-2026 papers) and read the originals for every
number you adopt. Starting points to verify (not exhaustive): @HINTS@

Part A, distance. Find every relevant published distance to @NAME@ (most recent and precise first), including at least:
Gaia parallax (Vasiliev & Baumgardt 2021 = BV21, and other EDR3/DR3 cluster parallaxes, with their parallax zero-point
treatment), kinematic distances (Baumgardt et al. 2019; BV21), RR Lyrae (PL/PLZ/PW relations in NIR, mid-IR or Gaia
bands; which calibration), type II Cepheids / SX Phe, eclipsing binaries, TRGB, white-dwarf cooling sequence, subdwarf
main-sequence fitting, ZAHB/HB-model distances, and isochrone/CMD fits. For each: value with its kind (true modulus mu0,
or apparent in which band), stat and sys errors, method and calibration, the reddening it assumed and whether it depends
on it, source with table/entry. Classify each as isochrone-independent (geometric or empirically calibrated) or
model-dependent (isochrone/CMD/HB-model fits share the age-distance degeneracy and must not set our prior; list them as a
cross-check only). Open BV21's tables (audit/A3_distance_reddening_data/bv21/x/) and record exactly which inputs BV21's
mean distance for this cluster combines (Gaia parallax? kinematic? which literature values) and whether those are
isochrone-independent. Combine the isochrone-independent values into a recommended mu0 +- sigma with a realistic
systematic (state the method; inflate for disagreement).

Part B, reddening. Get: SFD98 at the cluster centre and over the ACS field (~3.4' x 3.4'; query the IRSA dust service
yourself; record SFD and the SF11-recalibrated value), Planck (2014 / GNILC) if you can, 3D maps where the cluster is
covered (Bayestar19 Green et al. 2019 for dec > -30 deg; Lallement/Vergely 2022; Edenhofer et al. 2024 within their
distance range; for a halo cluster beyond the dust layer the 2D total applies), Harris 2010, cluster-specific
determinations that do not come from isochrone fitting (spectroscopic Teff vs colour, RR Lyrae minimum-light or
period-colour reddenings, eclipsing binaries, Na D / DIBs, HI), and isochrone-fit reddenings (mark model-dependent).
Differential reddening across the ACS field (e.g. Legnardi et al. 2023 HST maps; others) and its size. Note which E(B-V)
scale each value is on (SFD raw vs SF11 vs Johnson). Recommend E(B-V) +- sigma.

Part C, ages. Compile every published age of @NAME@ useful in a comparison table: absolute isochrone ages with any model
family (DSEP, BaSTI, PARSEC, Victoria-Regina, MIST, Y2, ...), Bayesian / synthetic-CMD fits, eclipsing-binary ages,
white-dwarf cooling ages, and relative ages with the absolute scale they were put on (e.g. Marin-Franch et al. 2009,
Dotter et al. 2010/2011, VandenBerg et al. 2013, Wagner-Kaiser et al. 2017, O'Malley et al. 2017, Valcin et al. 2020,
Forbes & Bridges 2010, Gontcharov et al. 2023/2024, and anything newer, e.g. 2024-2026). Always include every age that Ying
et al. 2025 Table 7 lists for this cluster (paper text audit/A1_dl_ying2025/ying2025_raw.txt lines ~1185-1350; LaTeX
audit/A3_distance_reddening_data/arxiv_src/x/main.tex) and flag them. For each: age and errors exactly as published
(keep stat +- sys), [Fe/H], distance modulus and reddening adopted or fitted (with their kind), method, model family,
data (HST ACS Treasury or other), source with table/entry.

Part D, implications. Convert your recommended mu0 and E(B-V) to our mu606 and E68 (use the coefficients in
@OUT@/L0_conversions.json if it exists, otherwise A606 = 2.885 and E68 = 1.025 per E(B-V)), and compare them with our
current grid and box, Ying's Table 4 box and Table 7 values, and where our fits' posteriors sit (CONTEXT table;
audit A3 report F8/F9). Propose a box and a Gaussian prior for this cluster with reasons (a later agent sets the final
boxes with one rule for all clusters).

Part E, composition (light touch). While reading, record the spectroscopic [Fe/H] and [alpha/Fe] values you meet (with
source and method), and compare them with Ying 2025 Table 4's priors for this cluster (main.tex). [Fe/H] lies on the
same age-distance diagonal as the distance. @EXTRA@

JSON schema (@JSON@):
{"cluster": "...", "names": [...], "composition": [{"feh": float|null, "alpha_fe": float|null, "method": "...",
   "source": "...", "where": "...", "verified_in_original": bool}],
 "distances": [{"value": float, "kind": "mu0 | (m-M)_V | ...", "err_stat": float|null, "err_sys": float|null,
   "method": "...", "isochrone_independent": bool, "reddening_assumed": "...", "source": "Author et al. YEAR, Journal vol,
   page, arXiv id", "where": "table/eq/entry", "verified_in_original": bool, "notes": "..."}],
 "reddenings": [{"ebv": float, "err": float|null, "scale": "SFD98 | SF11 | Johnson | ...", "method": "...",
   "isochrone_independent": bool, "source": "...", "where": "...", "verified_in_original": bool, "notes": "..."}],
 "differential_reddening": {"summary": "...", "sources": [...]},
 "ages": [{"age": float, "err_stat": float|null, "err_sys": float|null, "err_text": "as published", "feh": float|null,
   "distance": "value and kind", "reddening": "value and kind", "method": "...", "models": "...", "data": "...",
   "short_ref": "Author+YEAR", "source": "...", "where": "...", "in_ying2025_table7": bool,
   "absolute_or_relative": "...", "verified_in_original": bool, "notes": "..."}],
 "recommended": {"mu0": float, "mu0_sd": float, "ebv": float, "ebv_sd": float, "mu606": float, "E68": float,
   "box_proposal": "...", "rationale": "..."},
 "bibliography": {"Author+YEAR": "full reference with arXiv id"}}"""

N6791_TASK = """You are a research astronomer doing a deep literature review of the old open cluster NGC 6791 for (1) a
literature-based prior box on distance and reddening for the user's Gaia sCMD fits, and (2) a compilation of published
ages. NGC 6791 is NOT in Ying et al. 2025; it is the subject of the user's own paper Dufresne et al. 2026
(arXiv:2605.21682; text in audit/A1_dl_ngc6791/dufresne2026.txt). Its pipelines fit Gaia G vs BP-RP with the grid DM =
apparent G modulus and grid E = E(B-V) with code coefficients A_G 2.740, A_BP 3.374, A_RP 2.035 (audit A3 F10; current
grid DM 13.23-13.50, E(B-V) 0.10-0.20; the DSEP mock used for the recovery test sits at E 0.20 = grid top, audit F33;
the paper's real-data run has 38 % of best cells at the E(B-V) ceiling, audit F34). Papers already on disk:
audit/A1_dl_ngc6791/ (Brogaard-type and Salaris 2024 texts, etc.).
Part A, distance: Gaia DR2/EDR3/DR3 cluster parallaxes with zero-point corrections (e.g. Cantat-Gaudin et al. 2018/2020,
Hunt & Reffert 2023, others), eclipsing binaries (Grundahl et al. 2008; Brogaard et al. 2011/2012), red clump,
asteroseismology (Kepler field: Basu et al. 2011, Miglio et al. 2012, others), and isochrone fits (model-dependent).
Part B, reddening: SFD98/SF11 (low latitude b ~ +11 deg; is the cluster behind most of the column?), Bayestar19 3D
(covered: dec +37.8), other 3D maps, spectroscopic/EB/asteroseismic determinations, isochrone-fit values; differential
reddening. Part C, ages: every published age (EB ages, white-dwarf cooling, asteroseismic, isochrone fits with each
model family, Dufresne et al. 2026), with errors as published, [Fe/H], distance/reddening adopted, method, source.
Part D: convert the recommended values to the pipeline's convention (apparent G modulus, code-scale E(B-V); use
@OUT@/L0_conversions.json if it exists) and propose a box/prior wide enough that neither the mock (DM 13.28, E 0.20) nor
the real data pile on an edge.
JSON schema (@JSON@): as for the globular clusters:
{"cluster": "NGC6791", "names": [...], "distances": [...], "reddenings": [...], "differential_reddening": {...},
 "ages": [...], "recommended": {"mu0":, "mu0_sd":, "ebv":, "ebv_sd":, "dm_G_apparent":, "ebv_code_scale":,
 "box_proposal": "...", "rationale": "..."}, "bibliography": {...}}
with the same per-item fields as described in @OUT@/driver/prompts/L1_NGC4147.txt (distances: value, kind, err_stat,
err_sys, method, isochrone_independent, reddening_assumed, source, where, verified_in_original, notes; reddenings: ebv,
err, scale, method, isochrone_independent, source, where, verified_in_original, notes; ages: age, err_stat, err_sys,
err_text, feh, distance, reddening, method, models, data, short_ref, source, where, in_ying2025_table7 (false),
absolute_or_relative, verified_in_original, notes)."""

L0_TASK = """You determine the extinction coefficients that convert literature distances and reddenings into the two
parameters of our fits (CONTEXT: mu606 = mu0 + A_F606W; E68 = E(F606W - F814W), ACS/WFC), with honest uncertainties.
1. A_F606W/E(B-V), A_F814W/E(B-V), E68/E(B-V) and R = A606/E68 for ACS/WFC at globular-cluster turnoff and subgiant
   stars (Teff 5000-7000 K, log g 3.5-4.5, [Fe/H] -2.3 to -0.7) and their dependence on Teff, [Fe/H] and on E(B-V) itself
   (non-linearity up to E(B-V) 0.2), for CCM89, O'Donnell 1994 and Fitzpatrick 1999 laws at R_V 3.1 (and R_V 2.9-3.3).
   Sources: Casagrande & VandenBerg 2014 (MNRAS 444, 392; their fits for ACS filters), Sirianni et al. 2005 Table 14,
   Schlafly & Finkbeiner 2011 Table 6, the MIST BC tables used by the audit (find the path in
   audit/A3_scripts/mist_ext_ratios.py; values in audit/A3_distance_reddening_data/mist_ext_ratios.txt), and your own
   computation if you can do it reliably (e.g. MIST BC grids at several Av). Read the originals.
2. The E(B-V) scales: SFD98 raw vs Schlafly & Finkbeiner 2011 (0.86) vs a "true" Johnson E(B-V) and what that means for
   converting map values, Harris 2010 values and spectroscopic values; and how to convert a genuine E(V-I) to E68.
3. For NGC 6791 (Gaia DR2/EDR3 G, BP, RP; turnoff Teff ~5600-6000 K, [Fe/H] +0.3): A_G, A_BP, A_RP per E(B-V) from
   Casagrande & VandenBerg 2018, the Gaia EDR3 extinction law (Riello et al. 2021 / Gaia auxiliary data), MIST; and whether
   the pipeline's 2.740 / 3.374 / 2.035 match a published source (which one, which band set, which Teff).
4. Recommend: values +- systematic for (a) a Johnson E(B-V), (b) an SFD map value, (c) a genuine E(V-I), for ACS; and
   the Gaia values for NGC 6791; and the implied-mu0 relation mu0 = mu606 - R E68 with R and its uncertainty.
JSON schema (@JSON@): {"coefficients": {"acs": {"A606_per_EBV": , "A606_sd": , "A814_per_EBV": , "E68_per_EBV": ,
"E68_sd": , "R_A606_over_E68": , "R_sd": , "E68_per_EVI": , "sfd_to_true_EBV": , "notes": "..."}, "gaia_ngc6791": {"A_G":
, "A_BP": , "A_RP": , "E_BPRP_per_EBV": , "sd": , "code_values_source": "..."}}, "tables": [...], "sources": {...},
"recommendation": "..."}"""

S1_TASK = f"""You set the new literature-based distance/reddening boxes for every fit, with one rule for all clusters,
and preview what they do to the ages with the existing grids.
Inputs: {OUT}/L0_conversions.json/.md; {OUT}/L1_*.json ... L9_*.json and their .md reports (some may be missing if an
agent failed: then use the audit's A3 values for that cluster and say so); CONTEXT.md; {AUD}/A3_distance_reddening.md;
{AUD}/verify/F05_*.json, F06_*.json, F12_both.json, F33_both.json; {AUD}/AUDIT_REPORT.md if it exists.
1. Rule. Default (adopt or improve; justify any change, and apply the same rule everywhere):
   - centres: mu0 from isochrone-independent distances only; E(B-V) from credible isochrone-independent reddenings on a
     consistent scale; isochrone-fit values only as a cross-check;
   - sigma: total (stat + sys + disagreement between methods), with floors (mu0 >= 0.03 mag; E(B-V) >= 0.01 mag or
     10 %), plus the conversion uncertainty (L0) and differential reddening where relevant;
   - our parameters: mu606 = mu0 + A606 E(B-V), E68 = k E(B-V). mu606 and E68 are correlated through E(B-V), so the
     natural box is in implied mu0 = mu - R E (R = A606/E68) and E68, i.e. a parallelogram in our (mu606, E68) grid;
   - literature box = +-3 sigma in implied mu0 and +-3 sigma in E68 (E68 >= 0); grid range = the rectangle containing
     it, rounded outward (0.01 in mu, 0.005 in E); plus a Gaussian prior (mu0, sd; E68, sd) to multiply into the
     posterior weights. Recommend which to use in production (flat literature box, or prior inside a grid that covers
     at least +-4 sigma) and why, considering that the KS valley runs along age-distance, so whatever constrains mu sets
     the age for the small-N clusters.
2. Per fit (every GC fit in the CONTEXT table): fraction of the new box (and of its +-2 sigma core) covered by the
   existing grid; the exact dm_grid / ebv_grid additions (ranges and steps, as in setup.json) needed to cover it. These
   need new Slurm grid runs: the user's decision; do not submit anything.
3. Preview with the existing grids (login node; frozen production code). Copy {AUD}/A3_scripts/distance_prior_test_v2.py
   (it reproduces production exactly; do not edit the original) into {OUT}/S1_scripts/ and adapt it. First check that
   it reproduces each production posterior_summary.csv. Then for every GC fit: strict posterior (i) in the new
   literature box intersected with the existing grid, (ii) with the Gaussian prior, (iii) production; age mean +- sd,
   runs with weight, weight shares on the new box's edges and on the existing grid's edges. Flag every preview that the
   existing grid truncates (then it is not a final number).
4. NGC 6791: its box in its own convention (apparent G modulus, code-scale E(B-V)) and the grid additions; preview only
   if cheap (read-only on /dartfs-hpc/scratch/f007058/scmd_ngc6791_real and analysis_noco).
5. Outputs: {OUT}/BOXES.md (the rule; per cluster: sources -> centre, sigma, box, prior, grid additions, preview);
   {OUT}/boxes.csv; {OUT}/boxes_table.png made by {OUT}/boxes_table.py in the style of
   /dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/age_table.py (same colours, fonts, banding; columns: cluster |
   adopted mu0 +- sd (sources) | adopted E(B-V) +- sd (sources) | new box mu606 | new box E68 | old box (Ying T4) | age:
   production / new box / prior), footnotes with short references. Read the PNG yourself and fix any overlap or
   clipping. Finally {OUT}/BOXES.json:
   {{"rule": "...", "boxes": [{{"cluster": , "mu0": , "mu0_sd": , "ebv": , "ebv_sd": , "mu606_center": , "E68_center": ,
   "box_mu0": [lo, hi], "box_E68": [lo, hi], "grid_mu606": [lo, hi], "grid_E68": [lo, hi], "prior": {{...}},
   "existing_grid_coverage": {{...}}, "grid_additions": {{...}}, "preview": {{...}}, "sources": [...]}}], "recommendation": "..."}}
   Report file: BOXES.md (end it with "END OF REPORT" after writing BOXES.json)."""

S2_TASK = f"""You build the literature age table that the user asked for: "other literature ages, and make a table like
the .png [/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/age_table.png], referencing his [Ying et al. 2025, The Absolute
Age of Milky Way Globular Clusters, ApJ 987, 52, arXiv:2505.02969] paper". Look at age_table.png and age_table.py first.
Check first whether the published ApJ version of Ying et al. 2025 (ApJ 987, 52) or a later arXiv version (v2, ...)
differs from the arXiv v1 on disk in Table 7 (and Tables 4/5); use the published numbers where you can reach them and
note any difference. Inputs: the "ages" lists of {OUT}/L1_*.json ... L9_*.json and their .md reports (if one is missing, search the literature
for that cluster's ages yourself); Ying 2025 Table 7 ({AUD}/A1_dl_ying2025/ying2025_raw.txt lines ~1185-1350 and
{AUD}/A3_distance_reddening_data/arxiv_src/x/main.tex), which already compares with literature; our current ages, read
from the fit directories exactly as age_table.py does (copy its functions, do not import or edit it); audit findings
{AUD}/verify/F03_*.json (NGC 5053's published row), F24_both.json (47 Tuc), F25_both.json (M15), F01/F06 (edge fits).
1. {OUT}/lit_ages.csv: one row per (cluster, source, method): cluster, age, errors as published, [Fe/H], distance
   modulus with kind, reddening with kind, method, models, data, short_ref, in_ying2025_table7, absolute/relative, notes.
2. {OUT}/lit_ages_table.py -> {OUT}/lit_ages_table.png (one PNG per group of clusters if one is too tall:
   lit_ages_table_1.png, _2.png, ...; plus lit_ages_refs.png with the full reference list). Style of age_table.py (same
   colours INK/MUTED/RULE/BAND, fonts, per-cluster banding); layout like Ying 2025 Table 7: Age (Gyr) | [Fe/H] |
   Distance modulus | Reddening | Method (Source). Per cluster: Ying 2025 rows (2D KS, Voronoi, DEB where present) first,
   then our fits (labelled with the isochrones and number of sets, as in age_table.png), then the literature by year.
   Mark sources that Ying 2025 Table 7 cites (dagger) and relative-scaled ages. Footnotes: our and Ying's moduli are
   apparent F606W moduli and E = E(F606W-F814W); other rows give their kind in the cell (e.g. "(m-M)_V 15.39",
   "mu0 15.15"); NGC 5053's published 2D-KS row comes from his fiducial-line file (his 2D-KS file gives ~11.9, F03);
   his 47 Tuc and M15 2D-KS rows cannot be reproduced from his files (F24, F25); our M30, M55 and M15 (W) ages are
   box-corner / age-ceiling fits (F01, F06). Put NGC 6791 (not in Ying 2025) in a separate PNG
   lit_ages_table_ngc6791.png if L9 found ages. Read every PNG yourself and fix overlap, clipping and tiny fonts.
3. {OUT}/lit_ages.md: what you did, the table in markdown, the takeaways per cluster (where Ying's and our ages sit
   relative to the literature; which literature ages share data/models with whom), and caveats; end with "END OF REPORT"
   after writing {OUT}/lit_ages.json: {{"rows": [...same fields as the csv...], "pngs": [...], "bibliography": {{...}}}}."""

C1_TASK = f"""You are a skeptical referee of the literature-box research in {OUT}: BOXES.md/.json, boxes.csv,
boxes_table.png, lit_ages.csv/.md/.json, lit_ages_table*.png, the L0-L9 reports. Check:
(1) at least 15 numbers, including every adopted centre (distance and reddening) and a sample of ages: re-verify each
    against the original source yourself (fetch it);
(2) that isochrone-dependent distances and reddenings were kept out of the centres;
(3) conversions and arithmetic: recompute mu606, E68 and every box from the stated rule;
(4) consistency of the rule across clusters; whether the sigmas are realistic (not so narrow that they truncate the
    posterior, not so wide that they are uninformative);
(5) reproduce one or two preview numbers (S1_scripts);
(6) missing literature: search for 2022-2026 work on each cluster's distance, reddening and age that was missed;
(7) the PNGs: read each one; readability, clipping, overlaps, numbers matching the csv, references complete.
Write {OUT}/CRITIC.md: a numbered list of REQUIRED fixes (each with the correct value and its source), then optional
suggestions, then "END OF REPORT". Your final reply is just the path."""

F1_TASK = f"""You finish the literature-box research in {OUT}. Read CRITIC.md and apply every required fix (and the
optional ones that are cheap and clearly right) to BOXES.md/.json, boxes.csv, lit_ages.csv/.json/.md and the scripts;
regenerate boxes_table.png and lit_ages_table*.png and read each PNG to check it. Record what you changed in
{OUT}/FIXES.md. Then write {OUT}/REPORT.md for the user (George), plain English, absolute paths, short sections:
1. Bottom line: the recommended boxes/priors (table in our convention: implied mu0 and E68, the mu606 x E68 grid
   rectangle, the Gaussian prior), how they differ from Ying's Table 4 boxes, and which one to use in production.
2. Why, per cluster (2-4 lines each, with the key sources and the isochrone-independent methods behind each centre).
3. What changes for the ages: the previews with the existing grids (production vs new box vs prior), clearly flagging
   previews that the existing grid truncates; the exact grid additions each fit needs (new Slurm runs, the user's call).
4. The literature age table (paths of the PNGs) and its main takeaways relative to Ying 2025 and our fits.
5. Open issues and what could not be verified.
6. Files.
Last line "END OF REPORT". Your final reply is just the path of REPORT.md."""


COMMON_MD = COMMON.split("When completely done")[0] + """When completely done, append a last line "END OF REPORT" to
the report. Your final reply is just the path of the report."""


def write(name, task, report, js):
    head = COMMON_MD if js.endswith(".md") else COMMON
    p = head.replace("@REPORT@", report).replace("@JSON@", js) + "\n\n" + task.replace("@JSON@", js).replace("@OUT@", OUT)
    p = re.sub(r"(?<![/\w])audit/", AUD + "/", p)          # relative audit/ paths -> absolute
    open(f"{D}/prompts/{name}.txt", "w").write(p)
    print(name)


write("L0_conversions", L0_TASK, f"{OUT}/L0_conversions.md", f"{OUT}/L0_conversions.json")
for cl, (name, full, hints) in GC.items():
    extra = ("For M55 this is NOT light: the audit's largest M55 correction (-1.4 Gyr) assumes Table 4's [alpha/Fe] = 0.40 +- 0.1 "
             "(Rain et al. 2019) is right and Ying's var files (N(0.2, 0.1)) are wrong. Read Rain et al. 2019 and the other "
             "spectroscopic M55 abundance studies (e.g. Carretta et al. 2009/2010 and newer) and give the best [alpha/Fe] "
             "+- sigma with the alpha elements used." if cl == "M55" else "")
    write(name, GC_TASK.replace("@NAME@", full).replace("@HINTS@", hints).replace("@EXTRA@", extra),
          f"{OUT}/{name}.md", f"{OUT}/{name}.json")
write("L9_NGC6791", N6791_TASK, f"{OUT}/L9_NGC6791.md", f"{OUT}/L9_NGC6791.json")
write("S1_boxes", S1_TASK, f"{OUT}/BOXES.md", f"{OUT}/BOXES.json")
write("S2_ages_table", S2_TASK, f"{OUT}/lit_ages.md", f"{OUT}/lit_ages.json")
write("C1_critic", C1_TASK, f"{OUT}/CRITIC.md", f"{OUT}/CRITIC.md")
write("F1_final", F1_TASK, f"{OUT}/REPORT.md", f"{OUT}/REPORT.md")
