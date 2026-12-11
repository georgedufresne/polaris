# Completeness critic: what the audit (AUDIT_REPORT.md, VERIFIED.json, A1-A8) misses or under-verifies

Written 2026-12-10 from CONTEXT.md, AUDIT_REPORT.md, AUDIT_SUMMARY.txt, VERIFIED.json, A1-A8 *.md and verify/*.json. Read-only;
the only computation I ran was a refit of the section 2.2 table (below). Items are ranked by how much they could change the report's conclusions.

## Gaps that could change the headline

1. **W's accuracy above 14 Gyr was never checked, but rank 1 depends on it.** A6 (l.354-356) lists "W's age-head accuracy above
   14 Gyr" as not verified. The gc_v7 validation table only covers 13/14 Gyr (A6 l.265). Rank 1 (M55/M30/M15 W ceiling fits) and the
   claim "W cannot fit young" both depend on W being right at 15-17 Gyr, at M30/M15 metallicity ([Fe/H] about -2.3) and at M55's
   [alpha/Fe]. Nobody checked whether the ying8 var sets fall inside W's training domain (no auditor mentions training range or
   extrapolation). Needed: W against Catherine's dsepX tracks for a few M30/M55 var sets at 12/15/17 Gyr.
2. **The "one-change" test with Ying's isochrones in our pipeline exists only for NGC 4147 and M15.** M30, M55, NGC 5053 and
   NGC 5466 have Zenodo isochrones but no Ying-iso fit, not even a rescore of his best cells. So the claims "M30/M15 W are W failures"
   and "Ying's isochrones settle 0.09-0.12 mag beyond BV21" rest on two clusters plus his own pipeline. A login-node rescore of his top
   cells in our pipeline is feasible.
3. **The -19.4 Gyr/mag age-distance relation is driven by the ceiling fits.** Refitting the section 2.2 points: all 8 give
   -20.7 Gyr/mag (r -0.92); the 5 interior fits (47 Tuc, NGC 5466, NGC 5053, NGC 4147, NGC 6362) give -13.8 Gyr/mag (r -0.93). For
   M30, M55 and M15 W, both mu (box floor) and age (ceiling) are set by the box and the grid, so the "flat valley" slope partly measures
   the prior box. Quote the interior-only slope, and recheck the "at Ying's distance W gives his ages" numbers with it.
4. **The M55 [alpha/Fe] error (rank 3) rests only on Table 4.** Rain et al. 2019, the source of the 0.40, was not read, and no
   spectroscopic M55 [alpha/Fe] (e.g. Carretta 2009/2010) was checked. If 0.2 is closer to the literature, Table 4 is the typo, not the
   var files. The -1.4 Gyr is an importance reweighting on 27 effective runs, entangled with the ceiling, never refit. The "corrected W
   ~13.7-13.8" adds two untested shifts.
5. **No other prior was checked against the original papers.** [Fe/H], Y, CMIXLA (mixing length) and the other Table 4 priors were
   compared with Table 4 and the Zenodo files only (A8 l.242, l.395). The user asked for the original papers. [Fe/H] and mixing length
   lie on the same age-distance diagonal as distance, so these priors bear on the age as directly as the boxes do.
6. **The Ying 2025 used is arXiv v1 (5 May 2025), not the published ApJ 987, 52.** `A1_dl_ying2025/ying2025_raw.txt` l.1-9 and
   `A8_dl/ying2025_src` are both arXiv. The high-severity NGC 5053 finding (F03), the M55 [alpha/Fe] prior, the Table 5 slips and every
   Table 7 distance used in F05 should be checked against the journal version (and any later arXiv version) before anything is said
   to Ying. Milone 2012 was likewise read only from arXiv v1 (A1 l.32: the A&A page was a captcha).
7. **The M15 DSEP4 vs Ying-isochrone gap (1.6 Gyr in the same pipeline: 14.21 vs 12.57) is never broken down.** The report calls it
   "isochrone age scale" (section 2.2). The 12% Z lever (F22) was applied only to W, although A6 says DSEP4 uses our Z. Neither MIST
   vs PHOENIX BCs, nor diffusion, nor the cocoef/alexcoef build differences were quantified for M15 DSEP4. This is the cluster with the
   most CPU invested and the original question.
8. **Our AST error model differs from Ying's, and the audit does not mention it.** Ours takes both filters' errors from one artificial
   star; his MakeTestCMD draws them independently per filter (memory `m15-ast-errors-correlated`: r about +0.84, MS 1.7-1.9x wider).
   It matters for every "his pipeline vs ours" comparison (F20 MS width, F26 weighting, F29 anchors), and the correlation was measured
   only for M15 and 47 Tuc, never for the ying8 clusters.
9. **PHOENIX vs MIST BCs: Ying-iso fits in our pipeline are not like-for-like with his paper.** F41 ("few mmag; small") was checked
   only by its own auditor (unverified-low). A 0.01-0.02 mag colour difference near the turnoff moves E and mu, and through the valley
   that is 0.2-0.4 Gyr. The NGC 4147 "his isochrones in our pipeline 12.55 ≈ his 12.48" match therefore changes two things at once.

## Contradictions and status problems

10. **F01 is listed as "confirmed", but its impact verifier said "uncertain"** (`verify/F01_impact.json`). That verdict says "'not by
    the statistic' is false for NGC 4147" and that M30's 14 Gyr cut (11.80) is a single cell. By the report's own rule (confirmed =
    fact and impact both agree), F01 is disputed/uncertain, so the summary's "all confirmed" for rank 1 is wrong.
11. **A7 F9 vs F30/C17 on the SGB window centre.** A7 F9 says moving the window centre by 0.1 mag gives "no age bias". C17 (F30)
    says NGC 6362's SGB 18.24 vs his 18.19 is worth -0.2 Gyr. The setup windows for M30 (18.00 vs ridge 18.10) and M55 (17.29 vs
    17.363), two of the disagreeing clusters, are 0.07-0.10 mag off our ridge, and the effect was not tested for them.
12. **Rank 4 lumps confirmed and refuted items.** "No binaries" (F10) was impact-refuted (disputed, <=0.3 Gyr, sign uncertain), and
    "MC off" is +0.05 Gyr, yet both sit in the "glaring mistakes, all confirmed" list. The ranking is effectively by BCs (a crude
    curve-matching estimate) and overshoot (an upper-side TAMS estimate), neither of which is a fit.
13. **The two Z-lever methods differ by 2-6x and the report quotes the smaller.** F22: 47 Tuc A -0.07 vs B -0.43, NGC 5466 -0.12
    vs -0.26, NGC 6362 -0.21 vs -0.35, M30 -0.06 vs -0.20. The headline uses method A. The `--z-factor 1.0` refit that would settle it
    was not run.
14. **The MS-width / PSF deficit is stated two ways.** F20's title says "~0.003 mag (sigma)", the report says "0.005-0.009 mag (in
    quadrature)", and A7's per-cluster F14 table says "M30 not tested" while C8 gives an M30 result. Use one definition throughout, and
    note who ran the M30 test.
15. **47 Tuc local PDMF slope.** A2 F12 gives W -0.22 +- 0.14; the report table gives "0.0 +- 0.2 (W, 2 seeds)". R2 then uses 0.0
    to project +0.3-0.8 Gyr for 47 Tuc W. Which is it?

## Under-verified (one source, one auditor, or not computed)

16. **The headline "code, configuration and inputs are sound" rests on 60 unverified-low/info items** (F36-F95), each checked only
    by its own auditor. That includes the posterior reproduction (F64), the KS correctness (F65), the null (F67), data completeness
    (F85), fit-star selection (F90), the var-file identity (F74) and the MC-on checks for DSEP4 (F71/F72, your standing rule). Medium
    findings got one combined "both" verifier; F14, F31 and F32 have no verify work directory (their verdicts reread the auditor's
    numbers).
17. **The KS implementation was reviewed by reading the code** (A5 F3/F4), not checked against an independent 2D-KS implementation
    or a toy case with a known answer. Only the NGC 6791 mock recovery (F68) tests it end to end, and that grid is edge-truncated (F33).
18. **The seed-to-seed spread of the production posterior means was not measured.** D3 says each common seed shifts the whole surface
    by 0.3-0.8 null sd, and K x N rescoring covered only 15-20 runs per age. No production fit has a second-seed posterior, so the
    "<=0.5 Gyr" bound on means is inferred.
19. **NGC 6791 real-data numbers are not computed.** The BC effect (+0.4-0.8) is curve matching. Overshoot is +1.0-1.3 as an upper
    bound, possibly ~0 with a mass ramp. No fehp025/fehp050 real-data rescore was run, although a few runs fit in the login-node
    budget. The running `scmd_ngc6791_real` rerun was not inspected beyond "inherits the bugs". A6 says the sCMD_July_11 ↔
    Isochrones_Only_July_10 link rests on names and dates only.
20. **Literature not read, or read only as abstracts or citations.**
    - A3 F5: the box-source quotes are "from the abstracts unless marked".
    - A3: Kovacs & Walker 2001 and Piotto 1990 (M30) not checked; Dutra & Bica 2000 (the M15 E floor, which drives F06's M15 and M55
      E-floor arguments) not read.
    - A3 F6: the SFD E(B-V) values are not re-verified (IRSA folder empty), yet F12/C4's "M55 at SFD E gives 13.1-13.7" uses them.
    - A1: Bedin et al. 2008b (NGC 6791 ~30% binaries) not checked.
    - A2: Martinez-Medina journal volume not checked.
    - `A1_dl_vizier/` is empty.
21. **Clusters or fits skipped in per-cluster tests.**
    - A1 binary-impact runs: none for NGC 5466, NGC 6362 or M15 W.
    - F13 PSF test: 47 Tuc DSEP4 only ("W probably similar (not tested)").
    - F17: Ying's isochrones at -0.45 for 47 Tuc not tried.
    - F29: the 47 Tuc SGBartStar effect on his age is untested.
    - NGC 6362's [alpha/Fe] prior sd 0.086 instead of Table 4's 0.03 (F28) was found but never propagated.
    - M30 has no fit other than W (no DSEP4, no Ying-iso), so "W vs DSEP-type morphology" (C21, step 10) is open.
22. **Ying's 47 Tuc, M15 and NGC 6362 references stay unresolved** (F24, F25, F30). F24 rests on a 15%-complete run with a non-paper
    setup. The report's "our fits agree with Ying" for 47 Tuc is therefore agreement with an unverified number.
23. **The edge-widening effects (C2: M30 +0.95, M55 +1.07, NGC 4147 -1.01, ...) are linear extrapolations.** The report itself says
    the method "fails when there is a second mode", and M55 and NGC 4147 have second modes. Next-step 5's expected effects inherit this.
24. **F21 (truncated M15.dat) gives "<=0.1-0.2 Gyr" as an estimate, not a fit.** It was made after A7's full-catalogue valley was
    ruled an E-step artefact, so nothing measured backs it.

END OF REPORT
