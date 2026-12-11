# FIXES (F1_final): changes made in response to CRITIC.md
Started 2026-12-11. Entries appended as each fix is made.

## Fixes 3, 4, 5 (box inputs) — `S1_scripts/make_boxes.py` edited in place (pre-fix copy: `F1_scripts/make_boxes_before_F1.py`; old outputs in `F1_scripts/before/`)
- **Fix 3, exact Lengen+2026 inputs** (VizieR J/A+A/706/A87, values as re-read by CRITIC W1): NGC 4147 16.1847 +- 0.0328
  (was 16.185, 0.033), NGC 5053 15.9405 +- 0.0285 (was 15.94, 0.03), NGC 5466 15.7655 +- 0.0265 (was 15.77, 0.03),
  M15 14.8746 +- 0.0226 (was 14.875, 0.025).
- **Fix 4, reddening rule applied the same way everywhere.** Coded explicitly in the script (`EBV`, `cerny()`, `KALUZNY`):
  - Cerny+2020 Table 1 (m-M)_0 moved from their E(B-V) to the adopted one with dmu0/dE(B-V) = -1.8 (ZAHB alignment in V/I,
    A_I; the slope L4 used for M30) for **all seven** clusters: NGC 4147 16.37 -> 16.368; NGC 6362 14.47 (E 0.08) -> 14.492
    (L2 had 14.486 at E 0.070); M55 13.53 (0.12) -> 13.543; M30 14.52 (0.04) -> 14.511; NGC 5053 16.19 (0.01) -> 16.181;
    NGC 5466 15.98 (0.01) -> 15.971; M15 15.11 (0.08) -> 15.083.
  - Kaluzny EBs, mu0 = (m-M)_V - 3.1 E(B-V) at the adopted E: M55 V54 13.94 -> 13.590 (was 13.58 at E 0.115);
    NGC 6362 V40/V41 14.74 -> 14.529 (was 14.511 at E 0.075). Note: L3 (M55) argued d mu0/dE ~ 0 for the EB because the
    Teff comes from dereddened colours; I follow the critic's required fix (published relation), effect +0.002 on the centre.
  - NGC 6362 RR Lyrae and SX Phe inputs (M_V reddening-free; L2 had moved them to E 0.070): moved to the adopted 0.068,
    +0.006 each (14.49 -> 14.496, 14.512 -> 14.518).
  - **Not moved** (stated, not hidden): the optical RR Lyrae composites of NGC 4147, NGC 5053 and M15 (Li 2023, Muraveva
    2025) mix members at different assumed E(B-V); for NGC 4147/5053 |dE| <= 0.005 (<= 0.016 mag per family). NIR/Wesenheit
    RR Lyrae, T2Cep, kinematics and parallaxes are reddening-free. The 47 Tuc L8 composites were left as L8 built them
    (adopted E 0.028 vs their 0.026-0.030).
- **Fix 5, BV21 subdwarf family relabelled and its reddening dependence propagated.** BV21 dereddened with Dotter+2010
  DSEP-fit E(6-8) (BV21 paper.tex l.299-308; Dotter E(6-8) PaperIX_ph.tex l.1193-1242, both read in the original by CRITIC
  W3). I did not shift the values (the MS-fit slope dmu0/dE68 ~ +5 is the critic's estimate, not a published number);
  instead 5 |E68_adopted - E68_Dotter| is added in quadrature to the sigma of every family containing a BV21 subdwarf
  distance: 47 Tuc 0.080 -> 0.087, NGC 4147 0.080 -> 0.083, M30 0.080 -> 0.084, M55 0.080 -> 0.087, NGC 5053 composite
  0.080 -> 0.084, NGC 5466 composite 0.080 -> 0.088, NGC 6362 composite 0.075 -> 0.076 (script values). Family labels now say
  "(Dotter10 DSEP E(6-8) dereddening)". The Huang+2019 SkyMapper giant family (M30) is labelled "calibrated on GC fiducials
  at compiled distances" (CRITIC W13). (The critic's alternative, rescaling the values, moves centres by <= 0.01 mag, W11.)
- Result (`S1_scripts/make_boxes.out`, `boxes_core.json`; all changes <= 0.010 mag in mu0, <= 0.003 in sd):

| cluster | mu0 +- sd before | after | m_noL before -> after | m_all before -> after | box implied mu0 after | grid3 mu606 before -> after | grid4 mu606 before -> after |
|---|---|---|---|---|---|---|---|
| M15 | 15.122 +- 0.071 | **15.119 +- 0.072** | 15.158 -> 15.156 | 15.086 -> 15.082 | 14.904-15.335 | 15.07-15.71 -> 15.07-15.71 | 14.97-15.81 -> 14.96-15.81 |
| 47Tuc | 13.263 +- 0.051 | **13.263 +- 0.051** | 13.266 -> 13.266 | 13.260 -> 13.260 | 13.111-13.415 | 13.11-13.59 -> 13.11-13.59 | 13.06-13.68 -> 13.06-13.68 |
| M30 | 14.602 +- 0.084 | **14.601 +- 0.085** | 14.653 -> 14.653 | 14.550 -> 14.548 | 14.345-14.856 | 14.38-15.08 -> 14.38-15.08 | 14.27-15.19 -> 14.26-15.19 |
| M55 | 13.529 +- 0.070 | **13.531 +- 0.071** | 13.550 -> 13.553 | 13.508 -> 13.509 | 13.319-13.742 | 13.53-14.17 -> 13.53-14.18 | 13.42-14.28 -> 13.42-14.29 |
| NGC4147 | 16.292 +- 0.075 | **16.292 +- 0.075** | 16.318 -> 16.319 | 16.265 -> 16.265 | 16.067-16.516 | 16.06-16.67 -> 16.06-16.68 | 15.99-16.78 -> 15.99-16.78 |
| NGC5053 | 16.138 +- 0.103 | **16.131 +- 0.103** | 16.200 -> 16.195 | 16.075 -> 16.068 | 15.823-16.440 | 15.82-16.58 -> 15.82-16.57 | 15.72-16.71 -> 15.71-16.71 |
| NGC5466 | 15.955 +- 0.093 | **15.945 +- 0.096** | 16.013 -> 16.008 | 15.897 -> 15.883 | 15.658-16.233 | 15.67-16.37 -> 15.65-16.37 | 15.58-16.49 -> 15.56-16.49 |
| NGC6362 | 14.455 +- 0.067 | **14.461 +- 0.067** | 14.480 -> 14.487 | 14.431 -> 14.436 | 14.259-14.664 | 14.35-14.94 -> 14.36-14.95 | 14.26-15.04 -> 14.26-15.05 |

E68 centres and sds are unchanged (E(B-V) inputs untouched).

## Fix 2 (Lengen 50/50 choice as a common systematic) and two optional checks — `S1_scripts/preview.py` edited in place
(pre-fix copy `F1_scripts/preview_before_F1.py`). New variants in every `S1_scripts/preview_<fit>.json`: `prior_noL` / `prior_all`
(prior centred on m_noL = no Lengen+2026, and on m_all = Lengen at full weight; same sd), `prior_Ecol` (sd(E68) (+) 0.02
isochrone-colour term; CRITIC optional), `prior_prodcell` (production best cell per (run, age), then multiplied by the prior;
CRITIC optional). All 12 fits rerun on the login node (~80 s each; logs `S1_scripts/F1_preview_<fit>.out`); all 12 production
posteriors still reproduce exactly. Summary (`F1_scripts/summarize_previews.py` -> `.out`; * = >= 2 % weight on an
existing-grid edge that cuts into the new box, i.e. truncated, not final; ‡ = >= 5 % at the age ceiling):

| fit | production | new box | prior (adopted centre) | prior before fixes | prior, m_noL centre | prior, m_all centre | range m_noL..m_all | prior + 0.02 colour term on E68 | production cell x prior |
|---|---|---|---|---|---|---|---|---|---|
| M15_DSEP4 | 14.21 ± 0.18* | 14.14 ± 0.19* | **14.19 ± 0.18*** | 14.19 ± 0.18* | 14.19 ± 0.18* (15.156) | 14.18 ± 0.17 (15.082) | -0.01 | 13.92 ± 0.41 | 14.19 ± 0.18* |
| M15_W | 15.83 ± 0.14‡ | 15.70 ± 0.24‡ | **15.71 ± 0.25‡** | 15.71 ± 0.25‡ | 15.70 ± 0.25‡ (15.156) | 15.72 ± 0.24‡ (15.082) | +0.02 | 15.66 ± 0.32‡ | 15.71 ± 0.25‡ |
| M15_yingiso | 12.57 ± 0.78* | 12.36 ± 0.55 | **12.50 ± 0.49** | 12.50 ± 0.49 | 12.41 ± 0.50 (15.156) | 12.58 ± 0.49 (15.082) | +0.17 | 12.83 ± 0.65* | 12.51 ± 0.49 |
| 47Tuc_DSEP4 | 11.72 ± 0.66 | 11.23 ± 0.84* | **11.64 ± 0.70** | 11.65 ± 0.70 | 11.62 ± 0.70 (13.266) | 11.67 ± 0.70 (13.260) | +0.05 | 11.85 ± 0.76 | 11.65 ± 0.70 |
| 47Tuc_W | 11.87 ± 0.61 | 11.64 ± 0.73 | **11.88 ± 0.55** | 11.89 ± 0.55 | 11.87 ± 0.55 (13.266) | 11.90 ± 0.55 (13.260) | +0.03 | 11.99 ± 0.63 | 11.90 ± 0.55 |
| M30_W | 16.36 ± 0.39* | 16.43 ± 0.36* | **16.46 ± 0.34*** | 16.46 ± 0.34* | 16.44 ± 0.35* (14.653) | 16.48 ± 0.33* (14.548) | +0.03 | 16.38 ± 0.37* | 16.46 ± 0.34* |
| M55_W | 15.47 ± 1.20* | 15.69 ± 0.88* | **16.05 ± 0.70*** | 16.06 ± 0.69* | 16.00 ± 0.74* (13.553) | 16.09 ± 0.67* (13.509) | +0.10 | 15.95 ± 0.70* | 16.06 ± 0.69* |
| NGC4147_W | 13.89 ± 1.59* | 13.89 ± 1.59* | **14.52 ± 1.46*** | 14.52 ± 1.46* | 14.14 ± 1.45* (16.319) | 14.88 ± 1.42* (16.265) | +0.74 | 14.71 ± 1.39* | 14.54 ± 1.45* |
| NGC4147_yingiso | 12.55 ± 0.79* | 12.55 ± 0.79* | **12.90 ± 0.89*** | 12.90 ± 0.89* | 12.76 ± 0.83* (16.319) | 13.07 ± 0.96* (16.265) | +0.31 | 13.07 ± 0.96* | 12.93 ± 0.90* |
| NGC5053_W | 13.27 ± 1.68* | 13.27 ± 1.68* | **14.14 ± 1.55*** | 14.08 ± 1.56* | 13.43 ± 1.59* (16.195) | 14.68 ± 1.36* (16.068) | +1.26 | 14.28 ± 1.49* | 14.15 ± 1.54* |
| NGC5466_W | 11.36 ± 0.83* | 11.37 ± 0.83* | **11.93 ± 0.96*** | 11.92 ± 0.94* | 11.66 ± 0.80* (16.008) | 12.26 ± 1.15* (15.883) | +0.60 | 12.00 ± 1.02* | 11.95 ± 0.96* |
| NGC6362_W | 12.47 ± 1.31* | 12.47 ± 1.30* | **12.35 ± 0.88** | 12.40 ± 0.88 | 12.14 ± 0.87 (14.487) | 12.55 ± 0.89 (14.436) | +0.41 | 12.33 ± 0.93* | 12.34 ± 0.87 |

- The fixes 3-5 move the adopted-centre prior ages by <= 0.06 Gyr (NGC 5053 +0.06, NGC 6362 -0.05, others <= 0.02).
- The ladder choice (m_noL vs m_all) is the dominant distance systematic for the small-N clusters: +1.26 Gyr NGC 5053,
  +0.74 NGC 4147 W, +0.60 NGC 5466, +0.41 NGC 6362, +0.31 NGC 4147 Ying-iso; <= 0.17 for M15, 47 Tuc, M30, M55 (pinned by
  their KS or by the grid). Because Lengen's offset from BV21 is a global zero-point difference (mean -0.15 mag anchors /
  -0.17 hosts, Lengen+2026 main.tex l.552; -0.08 to -0.28 for our eight), it moves all ages the same way: it must be carried
  as one common systematic (about +-half the range), not averaged down over clusters.
- Production cell choice then x prior agrees with the "best cell by KS-density x prior" rule within 0.03 Gyr everywhere: the
  cell-selection change does not matter.
- An extra 0.02 colour term on the E68 prior changes ages by <= 0.21 Gyr except M15 DSEP4 (-0.27) and M15 Ying-iso (+0.33);
  it loosens the E68 constraint so M15 fits drift toward their preferred E68.

## Fix 6 (boxes_table.png) and fix 8 (BOXES.md wording); BOXES.md / BOXES.json / boxes.csv regenerated
- `boxes_table.py` (pre-fix copy `F1_scripts/boxes_table_before_F1.py`): (a) the production column now carries the same
  */‡/§ flags as the other columns (e.g. M30 W 16.36*, M55 W 15.47*, NGC 4147 13.89*, M15 W 15.83‡, NGC 6791 8.37*);
  (b) reference footer completed: Cerny+2020, Bhardwaj+2021, Li+2023, Muraveva+2025, Kaluzny+2014/2015, Thompson+2020,
  Brogaard+2011/2012, O'Malley+2017, Chaboyer+2017, Dotter+2010 (as the source of the reddenings inside the BV21 subdwarf
  distances), Legnardi+2023, Fitzpatrick 1999; (c) footnote † that the NGC 6791 "old box" is the existing grid
  np.arange(13.23, 13.51, 0.01) x np.arange(0.10, 0.21, 0.01), not a Ying box; (d) new column "prior m_noL–m_all" (fix 2)
  with its footnote; figure widened to 21 in and group headers re-aligned. PNG read after regeneration: readable, no
  clipping or overlaps, values agree with boxes.csv.
- `boxes.csv`: new columns flags_prod, m_noL, m_all, lengen_mu, lengen_stat, age_prior_noL/_all (+ sd, flags),
  age_prior_Ecol, age_prior_prodcell.
- `S1_scripts/write_sections.py`: per-cluster tables now include production flags and rows (ii-a)-(ii-d).
- `BOXES.md` rebuilt by `F1_scripts/rebuild_boxes_md.py` (old version `F1_scripts/before/BOXES.md`): sect. 1 wording of
  the Lengen offset (fix 8: "mean 0.15 mag (37 anchors) and 0.17 mag (56 hosts), dispersions 0.08 and 0.15 (Lengen+2026
  l.552); 0.08-0.28 mag for our eight clusters"), the F1 rule additions (a)-(c), the ladder-systematic paragraph, 1a table
  and family list regenerated, CARMA V cross-check paragraph (fix 1), sect. 2 = new raw logs, sect. 3/4 regenerated, sect. 5
  table and text rewritten with the new numbers, sect. 6 (ladder bracket; cell selection shown not to matter; grid cost
  2.3-5.7x / 1.6-3.7x, corrected from 2.3-6.3x / 1.6-4.1x), sect. 7 two new caveats.
- `BOXES.json` regenerated by `F1_scripts/make_boxes_json.py` (same structure + lengen_input, ladder_bracket_centres,
  families_used, prior_m_noL/prior_m_all/prior_Ecol_0p02/prior_production_cell, production flags).

## Fixes 1 and 7 (literature ages) — CARMA V added, Thompson distance, Dufresne footnote
- **Fix 1, CARMA V** (Aguado-Agelet et al. 2026, arXiv:2608.27611, accepted A&A; Table `tab:results` re-read by me in
  `dl/critic/arx_2608.27611/x/aa61469-26.tex` l.134/156/159/164): NGC 4147 13.06 +0.13/-0.30 ([M/H] -1.52, E(B-V) 0.00,
  DM 16.43); NGC 5053 13.18 +0.26/-0.28 (-1.84, 0.01, 16.15); M15 13.34 +0.36/-0.27 (-1.85, 0.08, 15.08); NGC 5466
  13.17 +0.10/-0.28 (-1.69, 0.00, 16.00). Also read l.196: its DM prior is centred on BV21 (sd ~0.10) and its E(B-V) /
  [M/H] priors on Harris 2010, so its DMs are not independent of BV21. Appended to the `ages` lists of L1/L5/L6/L7
  (`F1_scripts/add_carma5.py`; pre-fix copies in `F1_scripts/before/`), keyed `Aguado-Agelet+2026` in
  `S2_scripts/build_rows.py` (KEYFIX; pre-fix copy `F1_scripts/build_rows_before_F1.py`). lit_ages.csv 213 -> 217 rows,
  references 89 -> 90; lit_ages.json, lit_ages.md (header note, sect. 3/4 counts, sect. 5 table regenerated, sect. 6
  M15/NGC 4147/5053/5466 statistics redone with `S2_scripts/lit_stats.py`) and all PNGs regenerated. DM / E(B-V) added as
  isochrone-fit cross-checks to BOXES.md sect. 1a and to addenda in L1, L5, L6, L7 (.md and .json `F1_addendum`). L1's
  statement that CARMA omits NGC 4147 corrected there (true for CARMA II only).
- **Fix 3 (L7 part)**: L7 addendum gives the tabulated Lengen e_mufit 0.0226 and withdraws the derived 0.025.
- **Fix 7**: Thompson+2020 row (L8 ages[6] and `build_rows.py` display override) now shows mu0 13.29 (EB; 4.55 +- 0.03 kpc),
  with the 13.224 caption value labelled as the CMD-comparison distance (L8 addendum). NGC 6791 PNG: footnote g on the
  Dufresne+2026 rows ("(m-M)_V = 13.333 +- 0.058" in the paper, l.34/898; shown as (m-M)_G by the audit's reading, A3
  F10) (`lit_ages_table.py`, `build_rows.py`).
- Optional, done: Gontcharov+2023b's "MNRAS 526, 5628" marked "(journal volume unverified)" in the reference list.
  Optional, not done: journal data for Valcin+2025 and Wagner-Kaiser+2017b (not verifiable here); Lardo, Valcin &
  Jimenez 2026 (no new per-cluster ages) not added.
- Every regenerated PNG was read: boxes_table.png, lit_ages_table_1-4.png, lit_ages_table_ngc6791.png, lit_ages_refs.png.
  All readable, no clipping or overlaps; CARMA V rows appear on pages 1-3, the Thompson row on page 4, footnote g on the
  NGC 6791 page.

## Not done (with reason)
- The optional mu0-E68 correlation model for reddening-dependent families: needs per-family derivatives that are not
  published; the centre shifts from the reddening moves are <= 0.01 mag, so the tilt is small (not computed).
- The optional reddening-free cross-check centre (kinematics + NIR/Wesenheit RRL + parallax only): not computed.
- No Slurm job, no grid change, no git commit (CONTEXT rules).

