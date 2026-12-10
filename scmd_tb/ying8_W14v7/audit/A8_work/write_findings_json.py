#!/usr/bin/env python3
"""Write audit/A8_ying_side.findings.json (A8 auditor findings, structured)."""
import json

R = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_ying_side.md"
F = []


def add(title, clusters, category, severity, claim, evidence, impact, fix, conf):
    F.append(dict(title=title, clusters=clusters, category=category, severity=severity, claim=claim, evidence=evidence,
                  impact=impact, fix_or_test=fix, confidence=conf))


add("Published NGC 5053 '2D KS' row comes from his fiducial-line (simple isochrone) fit file, not his 2D-KS results",
    ["NGC 5053"], "results-provenance", "high",
    "Table 7's NGC 5053 2D-KS row (13.14 +- 0.54 Gyr, [Fe/H] -2.31, mu 16.25, E 0.01) is reproduced to a few hundredths by "
    "his NGC5053_chi2_simple_iso.csv (iso_fit.py fiducial-line chi2) and not by his 2D-KS file, which gives 11.93 +- 0.53, "
    "-2.18, 16.34, 0.008.",
    "Gaussian rule s=0.003 (reproduces M30, M55, NGC 4147, NGC 5466 rows from their 2D-KS files): simple_iso file -> 13.16 +- 0.57, "
    "-2.33 +- 0.12, 16.257 +- 0.041, 0.008 +- 0.007; no width (0.002-0.01, 0.1-1x best) or [Fe/H] cut brings the 2D-KS file "
    "above 12.5 Gyr or mu below 16.33. Control: other clusters' simple_iso files give M30 14.08, M55 15.32, NGC 5466 12.74 "
    "(not their rows). Files: Catherine/NGC5053/utiles/NGC5053_chi2_2dKS.csv (2024-05-14), NGC5053_chi2_simple_iso.csv "
    "(2024-07-04); A8_work/ngc5053_alternatives.txt, simple_iso_rule_all.txt.",
    "His real NGC 5053 2D-KS age is ~11.9 +- 0.5 Gyr. Our W 13.27 +- 1.68 'agrees' with the published value only by accident; "
    "it is ~1.3 Gyr older than his actual 2D-KS result, the same pattern as NGC 4147.",
    "Use ~11.9 +- 0.5 (his 2D-KS file) as the Ying reference for NGC 5053; tell Martin Ying/Brian Chaboyer the Table 7 row needs correcting.",
    "high")
add("Published ages use only the cocoef >= 1 half of his model sets; the other half prefers different ages",
    ["NGC 4147", "NGC 5053", "NGC 5466", "M55", "M30"], "models", "high",
    "With the published rule, 100 % of the weight is on sets with cocoef >= 1 (conductive-opacity switch in his 2024 models); "
    "the cocoef < 1 half, ranked against its own best, gives ages 0.3-1.1 Gyr older in four of five clusters.",
    "ying_posterior_diagnostics.txt: best KS cocoef>=1 / <1 = 0.0100/0.0278 (NGC 4147), 0.0149/0.0289 (5053), 0.0167/0.0225 "
    "(5466), 0.0135/0.0297 (M55), 0.0114/0.0237 (M30); ages all vs cocoef<1 half: 12.42/12.70, 11.93/12.99, 11.64/11.37, "
    "12.28/12.76, 12.60/13.27. Switch documented in README (0.035 mag lower-MS jump at cocoef=1.0) and A6.",
    "A model-construction systematic of order +-0.5 Gyr absent from his error bars; the Table 1 cocoef prior is effectively truncated. "
    "Also alexcoef fixed at 1.5 and Z 1.121x (his ages ~0.2 Gyr younger than standard-Z models).",
    "Rebuild a few hundred sets with continuous cocoef (2025 code) and refit; quote the split as a systematic.",
    "high")
add("Synthetic-star errors anchored to the wrong magnitude (SGBartStar) in M55, NGC 5466 and 47 Tuc",
    ["M55", "NGC 5466", "47 Tuc"], "inputs-ast", "medium",
    "define_errors.f90 SGBartStar should be the SGB in AST units; M55 and NGC 5466 have the short/long-exposure boundary typed in "
    "(offsets -0.38/-0.59 and -0.80/-1.17 mag in V/I), 47 Tuc has M15's value (+0.54/+0.40).",
    "Catherine/<CL>/simulateCMD/define_errors.f90:5-6 vs his AS-test notebooks (NGC5466_AS_test.ipynb cells 4-9: SGB -13.373/-12.980, "
    "short/long -14.173/-14.148 = value used; 47Tuc_AS_test.ipynb SGB -13.554/-13.228; M55 earlier own value -13.7/-13.553 in "
    "Files_from_Martin/Analysis_code/cmd_fitting/define_errors.f90:6 and bin-6 edges -14.08/-14.14 of his M55 Verr/IerrBoundary.dat). "
    "M15, M30, NGC 4147, NGC 5053 correct. Error widths (sgbartstar_effect.txt): NGC 5466 MS +1 mag I 1.7 vs 3.9 mmag, SGB V 5.1-5.6 vs 1.6.",
    "MS errors ~25-55 % too small and SGB errors up to 4x too large in his M55/NGC 5466 sCMDs; 47 Tuc errors too large. Age effect "
    "not measured, expected small (<~0.3 Gyr). Bears on his M55 'width problem' argument. Our pipeline unaffected.",
    "Rerun his MakeTestCMD+KS with corrected SGBartStar for his best cells (Slurm).",
    "high")
add("47 Tuc published 2D-KS age not reproducible; on-disk 2D-KS run is 15 % complete and points to ~13.4 Gyr",
    ["47 Tuc"], "results-provenance", "medium",
    "47Tuc/outchi2 has 38,264 cells from 1,529 runs (118 complete); under the rule it gives 13.3-13.5 +- 0.7-0.9 Gyr, mu 13.37, "
    "not 11.76 +- 0.76; his Voronoi file with s=0.003 gives 11.72 +- 0.89, mu 13.40, E 0.018 = the published 2D-KS row.",
    "A8_work/tuc_outchi2_2dks.csv, tuc_rules.txt; best KS by age 11:0.0266 12:0.0214 13:0.0200 14:0.0206. path_config obs_type "
    "'fitstars.dat' = 78,435 stars over SGB +-3.5 mag (paper: +-2). SGBartStar = M15's.",
    "His 47 Tuc 2D-KS age is unverified and possibly the Voronoi result relabelled. Our 47 Tuc fits (11.7-11.9) agree with the published number anyway.",
    "Ask for the complete 47 Tuc 2D-KS outputs or rerun the missing runs.",
    "medium")
add("Only M15 2D-KS output on disk is a half-finished rerun pinned to the box corner; published M15 2D-KS row unverifiable",
    ["M15"], "results-provenance", "medium",
    "outchi2_2dks_rerun: 218,911 cells, no run with more than ~22 of 41 ages, 73 % of cells at (mu 15.6, E 0.08), best KS 0.036; "
    "rule gives 14.2-14.35 Gyr at mu 15.59, not 13.39, 15.49.",
    "m15_outchi2_2dks_rerun_all.csv, m15_2dks_rules.txt; M15 path_config obs_type 'fitstars.dat' = 69,648 stars F606W 15.15-22.14 "
    "(SGB +-3.5) vs sCMD deltaMag 3.0 -> stars outside the model range push mu to the box edge. Voronoi file reproduces the Voronoi row "
    "(13.3 +- 0.3-0.4, 15.45). Replica of his code (+-2 file) gives 13.2.",
    "His 13.39 +- 0.39 rests on files no longer on disk; the replica's 13.2 is the best check. M15 was fitted without his zero-point map "
    "(his ZPCR files are M2 stars and were not used).",
    "Rerun the replica with M15's SGBartStar and deltaMag 3.0 (README caveat) to firm up 13.2.",
    "medium")
add("His weighting is relative to the best fit, not a null test; posteriors' spreads are rule- and box-conditional",
    ["M15", "M30", "M55", "NGC 4147", "NGC 5053", "NGC 5466", "47 Tuc"], "statistics", "medium",
    "A Gaussian in KS - KS_min with s ~ 0.003 (~ his null sd scaled to N) reproduces his rows; his null (KS_2d_resample) has no "
    "(mu,E) optimisation, and every M15 fit is 9.5 null-sd above it in the replica, so read as a test it would give zero weight.",
    "Files_from_Martin/Analysis_code/cmd_fitting/vorbin_chi2.py:1249-1340 (null: 1M-star reference, 100k-star fake data, fixed mu,E); "
    "paper l.368-374 gives no weight formula; ying_rule_check_rerun.txt; replica README.",
    "Published errors barely scale with N because they measure the age-physics-distance degeneracy within ~1 null sd of the best, not N.",
    "State the rule; build the null with the same optimisation (A5).",
    "high")
add("Published posteriors pile on the long-distance edge of the Table 4 boxes and on the E floor",
    ["NGC 4147", "NGC 5053", "M55", "M30", "M15", "NGC 5466"], "priors-boxes", "medium",
    "Weight at mu top: NGC 4147 0.57, M55 0.22, NGC 5053 0.16, M30 0.13, NGC 5466 0.08; at E floor: NGC 4147 0.25, NGC 5053 0.21; "
    "M15 published E 0.08 = box floor; no weight on any short-distance edge.",
    "ying_posterior_diagnostics.txt; Table 4 boxes = his result-file ranges (utile_summary.txt).",
    "Box-truncated distances (mu errors 0.03) and ages held older than an unconstrained fit would give along the age-distance diagonal; "
    "A3 shows BV21 distances move his ages ~1 Gyr older still.",
    "Widen the boxes until no edge carries weight, or use independent distance priors.",
    "high")
add("M55 MC sets use [alpha/Fe] ~0.2, not Table 4's 0.40 +- 0.1",
    ["M55"], "inputs-priors", "medium",
    "Zenodo M55 var: [alpha/Fe] mean 0.202 +- 0.113 (0.2: 1721 of 2500); all other clusters match Table 4.",
    "zenodo_var_vs_tables.txt; main.tex l.155; the fit pulls [alpha/Fe] up (weighted 0.29) and [Fe/H] metal-rich (-1.79 vs prior -1.90).",
    "Estimated ~0.2 Gyr (with [alpha/Fe] 0.4 the M55 age would likely be younger); our W M55 fit inherits the same sets.",
    "Rerun a subset with [alpha/Fe] drawn from N(0.40, 0.1) (W can do this cheaply).",
    "medium")
add("His own fiducial-line fits put M30 and M55 at 14-15 Gyr, like our W fits",
    ["M30", "M55"], "results-context", "medium",
    "Same rule on his simple_iso files: M30 14.08 +- 0.74 (mu 14.70), M55 15.32 +- 0.55 (mu 13.81 = box bottom); his 2D KS gives 12.6/12.3.",
    "simple_iso_rule_all.txt; Catherine/<CL>/utile/<CL>_chi2_simple_iso.csv.",
    "The old-age preference for M30/M55 is not unique to W; which CMD region drives it should be checked.",
    "Compare KS residual maps of old vs 12 Gyr best cells for M30/M55.",
    "medium")
add("Table 5 errors: M15 binary fraction is M2's; PDMF citations wrong for M15 and 47 Tuc",
    ["M15", "47 Tuc"], "inputs-literature", "low",
    "M15 f_bin 0.013 = Milone 2012 NGC 7089 (M15 = 0.017 +- 0.003); Paust 2010 Table 3 has no NGC 7078 (M15 -1.00 is Ebrahimi 2020); "
    "47 Tuc -0.84 is Paust 2010, Ebrahimi 2020 gives -0.45 +- 0.12. Other entries match the cited papers.",
    "A8_dl/paust2010/paust2010_table3.txt; H_Ebrahimi.tex l.714-747; SollimaR1_plain.tex:228; milone2012_binary_fractions.csv.",
    "M15 f_bin negligible; 47 Tuc slope matters in our pipeline (A2); our setups use the correct values.",
    "Keep our M15 0.017 and 47 Tuc -0.45; note in any comparison.",
    "high")
add("NGC 6362: none of his fit can be checked",
    ["NGC 6362"], "results-provenance", "medium",
    "No Catherine/NGC6362 directory (no code, inputs, results); Zenodo isochrones identical for all sets; AST run truncated at 71,000. "
    "His notebook SGB is 18.19 (our setup uses rule 18.24) and zp 31.6087/30.88 (ours 31.6287/30.9003).",
    "A8_dl/martin_github_nb/NGC6362_data_cut.ipynb, NGC6362_AS_test.ipynb; inputs/NGC6362/prep.json.",
    "His 11.61 +- 0.98 is unverifiable; our 12.47 +- 1.31 is consistent with it.",
    "Optionally rerun with his SGB 18.19 for consistency.",
    "high")
add("Prior boxes in his results match Table 4; M55 and 47 Tuc code copies changed afterwards",
    ["M55", "47 Tuc", "M15", "M30", "NGC 4147", "NGC 5053", "NGC 5466"], "inputs-boxes", "info",
    "Result-file ranges equal Table 4 for all clusters with files; current M55 global_var has 13.7-14.2/0.05-0.15, 47 Tuc 13.30-13.45 (later edits).",
    "utile_summary.txt; m55_dir_provenance.txt (M55/outchi2 400/400 identical to M55_2dks_chi2.csv, written 2024-05-21..26).",
    "None for the published fits.", "None.", "high")
add("define_range [Fe/H] codes for NGC 4147/5053 swapped in several global_var copies - harmless",
    ["NGC 4147", "NGC 5053"], "code", "low",
    "M15, NGC 5466, M55 copies swap feh 182/225 in define_range; NGC 4147 and NGC 5053 copies are right.",
    "global_var.py diffs; define_range feh only used by find_two_eeps (Voronoi path), isochrone chosen by sCMD_vars via TestCMDPAR.sh.",
    "None for the 2D KS.", "Tidy if reused.", "high")
add("Undocumented colour zero-point map (ZPCR) in five of his fits, not in M15/47 Tuc",
    ["M30", "M55", "NGC 4147", "NGC 5053", "NGC 5466"], "data-processing", "low",
    "His 2D-KS fit stars for these clusters are zero-point corrected (median colour offset from the fiducial of the 50 nearest stars on the sky); the paper does not mention it.",
    "path_config.py obs_type; <CL>_data_cut.ipynb cells 10-13.",
    "Clusters not treated alike; map choice can matter for sparse clusters (memory note: no map flattens M15's KS-age curve).",
    "Test ying8 fits with his map vs ours vs none.", "high")
add("Paper inconsistencies (statistic, star window, isochrone count, naming, Table 1)",
    ["all"], "paper", "low",
    "2D KS is the 99th percentile, not the maximum; M15/47 Tuc path_config uses SGB +-3.5 files vs +-2 in text; 420,000 isochrones should be 410,000; "
    "'NGC 6809' for NGC 6362 among DEB clusters; M55 12.22 +- 0.56 vs 0.57; Table 2 HIP stars written as HD; Table 1 omits the sampled "
    "triple-alpha factor and has '16N + p'; [alpha/Fe] snapped to 0.2 dex (NGC 6362 0.32 +- 0.03 becomes 0.2/0.4).",
    "main.tex l.361, 115, 547, 553, 579, 87-102; reference.bib:1467 (HIP 46120, HIP 106924); vorbin_chi2.py:610; runlauncher.py:9.",
    "None on the ages individually.", "Note in any comparison or erratum.", "high")
add("gp_minimize optimiser noise and failed cells",
    ["all"], "statistics", "low",
    "Unseeded gp_minimize (50 calls) adds ~0.001 KS scatter per refit (replica seed check), ~1/3 of the s~0.003 weighting width; 3-9 % of his cells are failed fits (KS >= 1).",
    "m15_martin_replica README seed check; utile_summary.txt.",
    "Small broadening/low bias of minima.", "None needed.", "medium")
add("Verified OK: code/table consistency, inputs, M30/M55/NGC 4147/NGC 5466 rows",
    ["M30", "M55", "NGC 4147", "NGC 5466", "NGC 5053", "M15", "47 Tuc"], "verified", "info",
    "His code's binary fractions and PDMF slopes equal Table 5; sCMD isochrone [Fe/H] codes right; SGBartStar right for M15, M30, NGC 4147, NGC 5053; "
    "fit-star windows SGB +-2 for the ZPCR files; his M30, M55, NGC 4147, NGC 5466 2D-KS rows and M15 Voronoi row follow from his files with one rule; "
    "Zenodo [Fe/H] priors and Table 1 distributions match.",
    "Findings 1-5, 12, 20 of the report; ying_rule_check_rerun.txt.",
    "These published numbers are reliable as statements of what his pipeline gives.", "None.", "high")

summary = ("Martin Ying's Table 7: his own result files reproduce the M30, M55, NGC 4147 and NGC 5466 2D-KS rows with one rule "
           "(Gaussian weight in KS - KS_min, s~0.003), but the NGC 5053 row was computed from his fiducial-line fit file "
           "(his real NGC 5053 2D-KS result is ~11.9 +- 0.5 Gyr, not 13.14), and the M15, 47 Tuc and NGC 6362 2D-KS rows cannot be "
           "reproduced from anything on disk (M15 rerun half done and box-corner pinned; 47 Tuc 2D-KS 15 % complete and pointing "
           "to ~13.4 Gyr, while his Voronoi file gives the published 2D-KS row; no NGC 6362 code/results and defective isochrones). "
           "Inputs: his code matches his Table 5, but Table 5 has M2's binary fraction for M15 and swapped PDMF citations (47 Tuc "
           "-0.84 is Paust's; Ebrahimi gives -0.45); his M55 sets use [alpha/Fe]~0.2 instead of 0.40; SGBartStar mis-anchors the "
           "synthetic errors for M55, NGC 5466 and 47 Tuc. Models: only the cocoef>=1 half of his sets ever fits (the other half "
           "prefers 0.3-1.1 Gyr older ages), alexcoef fixed at 1.5, Z 1.121x. Statistics: his weighting is relative to the best "
           "fit, posteriors pile on the long-distance box edge (NGC 4147 57 %), and his quoted errors are conditional on rule and box.")
json.dump({"summary": summary, "report_path": R, "findings": F},
          open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_ying_side.findings.json", "w"), indent=1)
print(len(F), "findings")
