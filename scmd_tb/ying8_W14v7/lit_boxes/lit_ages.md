# Literature ages table (S2_ages_table, started 2026-12-10; revised by F1_final 2026-12-11)

**F1 revision (CRITIC.md fixes 1 and 7; details in FIXES.md).** Added the four CARMA V ages (Aguado-Agelet et al. 2026,
arXiv:2608.27611, accepted A&A; Table `tab:results` l.134/156/159/164, read in the original): NGC 4147 13.06 +0.13/-0.30,
NGC 5053 13.18 +0.26/-0.28, M15 13.34 +0.36/-0.27, NGC 5466 13.17 +0.10/-0.28 Gyr (BaSTI fits to the same HST ACS
F606W/F814W data; DM prior centred on BV21, E(B-V) and [M/H] priors on Harris 2010, tex l.196). Thompson+2020 (47 Tuc)
now shows the paper's distance mu0 13.29 (4.55 +- 0.03 kpc, l.773-776); 13.224 is only in a figure caption (l.964), for
the CMD comparison behind the 12.0 Gyr. NGC 6791 page: new footnote g, because Dufresne+2026 writes "(m-M)_V = 13.333 +-
0.058" (l.34, 898) and the table shows it as an apparent G modulus by the audit's reading (A3 F10). Gontcharov+2023b's
journal volume is marked unverified in the reference list. Rows 213 -> 217, references 89 -> 90.

Agent S2_ages_table. Rules: CONTEXT.md (write only in lit_boxes/, no Slurm, login-node only, downloads in dl/ as untrusted data).
Inputs: L1-L9 `ages` lists and reports, Ying et al. 2025 (ApJ 987, 52; arXiv:2505.02969) Table 7, our fit directories
(read as in ../age_table.py), audit findings F01, F03, F06, F24, F25. Results are appended as they are obtained.

## 1. Ying et al. 2025: published ApJ version vs arXiv v1 (checked 2026-12-10)

- arXiv:2505.02969 has only **v1** (submitted 5 May 2025; abstract page `https://arxiv.org/abs/2505.02969`, saved as
  `dl/ying2025/arxiv_abs/abs.html`, "Submission history: [v1] Mon, 5 May 2025"; comment "Accepted for Publication ApJ").
  There is no v2.
- Published version: Ying, Chaboyer, Boylan-Kolchin, Weisz & Goebel-Bain 2025, ApJ 987:52 (16pp), 2025 July 1,
  doi:10.3847/1538-4357/add471 (received 2024 Nov 21, revised 2025 May 2, accepted 2025 May 5, published 2025 June 26).
  Open-access PDF downloaded from iopscience to `dl/ying2025/apj_published/apj.pdf`, read with `pdftotext -layout`
  (`apj.txt`). **Read in the original.**
- **Table 7 (Summary of Results), published p. 11 (apj.txt l.763-811) vs arXiv v1 main.tex l.443-520: every number is
  identical** (all 8 clusters: Voronoi, 2D KS and DEB rows, [Fe/H], distance modulus, reddening, and the literature rows).
  Only typography differs ("2D K-S" for "2D KS"; author-name citations).
- **Table 4 (Individual MC input parameters with distance and reddening; apj.txt l.230-298) and Table 5 (sCMD
  construction parameters; l.380-395) are identical to v1** (main.tex l.146-221 and l.254-296): boxes mu / E(V-I)
  M55 13.8-14.1 / 0.08-0.15, M15 15.3-15.6 / 0.08-0.15, M30 14.6-14.9 / 0.0-0.10, NGC 4147 16.2-16.5 / 0.0-0.03,
  NGC 5053 16.1-16.4 / 0.0-0.03, NGC 5466 15.95-16.25 / 0.0-0.03, 47 Tuc 13.15-13.45 / 0.0-0.05, NGC 6362 14.40-14.80 /
  0.05-0.10; PDMF and binary fractions unchanged.
- Text: M55 age is "12.22 +- 0.57 Gyr" in the text (published l.723) but 12.22 +- 0.56 in Table 7, in both versions.
- Gontcharov citation keys in the published reference list: 2023a = MNRAS 518, 3036; 2023b = MNRAS 526, 5628. Table 7
  cites 2023a for M55 and 2023b for NGC 6362. Per L2/L3 (read in the originals), MNRAS 518, 3036 (arXiv:2211.12684) is
  paper IV (NGC 6362, NGC 6723) and MNRAS 526, 5628 (arXiv:2402.06524) is paper V (NGC 6397, M55). **So the
  two citations are swapped in the published version too**; the age values themselves (M55 13.0 +- 0.1 +- 0.8,
  NGC 6362 12.0 +- 0.1 +- 0.8) are those of the correct papers. Below each is attributed to the paper it comes from.
- Conclusion: the v1 numbers on disk are the published numbers; the table uses them.

## 2. Our current ages (read as in ../age_table.py; script `S2_scripts/our_fits.py` -> `S2_our_fits.json`)

Functions `post`, `nsets`, `ngc6791` copied from age_table.py (not imported); mu606 (`dm`), E68 (`ebv`) and [Fe/H]
(`feh`) read from the same `posterior_<variant>/posterior_summary.csv` (mean +- std). All read in the original files.

| cluster | isochrones (sets) | fit dir | variant | age (Gyr) | [Fe/H] post. | mu606 | E68 |
|---|---|---|---|---|---|---|---|
| M15 | DSEP4, MC on (500) | m15_final_mc_refined | strict_yingbox | 14.21 +- 0.18 | -2.29 +- 0.07 | 15.55 +- 0.02 | 0.093 +- 0.007 |
| M15 | W v1.4 (984) | m15_final_W14v7_1000_refined | strict_yingbox | 15.83 +- 0.14 | -2.38 +- 0.07 | 15.32 +- 0.02 | 0.082 +- 0.002 |
| M15 | Ying's isochrones, our pipeline (500) | m15_final_yingiso_refined | strict (whole grid) | 12.57 +- 0.78 | -2.23 +- 0.10 | 15.47 +- 0.08 | 0.073 +- 0.017 |
| M30 | W v1.4 (986) | ying8_W14v7/fits/M30_refined | strict | 16.36 +- 0.39 | -2.42 +- 0.09 | 14.61 +- 0.02 | 0.010 +- 0.007 |
| M55 | W v1.4 (991) | ying8_W14v7/fits/M55_refined | strict | 15.47 +- 1.20 | -1.89 +- 0.10 | 13.85 +- 0.06 | 0.088 +- 0.007 |
| NGC 4147 | W v1.4 (983) | ying8_W14v7/fits/NGC4147_refined | strict | 13.89 +- 1.59 | -1.78 +- 0.11 | 16.39 +- 0.09 | 0.008 +- 0.008 |
| NGC 4147 | Ying's isochrones, our pipeline (977) | ying8_W14v7/fits/NGC4147_yingiso_refined | strict | 12.55 +- 0.79 | -1.78 +- 0.10 | 16.47 +- 0.04 | 0.010 +- 0.008 |
| NGC 5053 | W v1.4 (992) | ying8_W14v7/fits/NGC5053_refined | strict | 13.27 +- 1.68 | -2.23 +- 0.14 | 16.26 +- 0.11 | 0.007 +- 0.007 |
| NGC 5466 | W v1.4 (997) | ying8_W14v7/fits/NGC5466_refined | strict | 11.36 +- 0.83 | -1.84 +- 0.14 | 16.17 +- 0.07 | 0.013 +- 0.009 |
| 47 Tuc | DSEP4, MC on (996) | tuc_final_mc_refined | strict_D17 | 11.72 +- 0.66 | -0.75 +- 0.04 | 13.39 +- 0.05 | 0.020 +- 0.009 |
| 47 Tuc | W v1.4 (687) | tuc_final_W14v7_refined | strict_D17 | 11.87 +- 0.61 | -0.74 +- 0.04 | 13.38 +- 0.05 | 0.024 +- 0.010 |
| NGC 6362 | W v1.4 (999) | ying8_W14v7/fits/NGC6362_refined | strict | 12.47 +- 1.31 | -1.06 +- 0.05 | 14.64 +- 0.10 | 0.071 +- 0.014 |
| NGC 6791 mock | OG (377) / DSEP3 physics on (390) / W v1.4 (411) | scmd_6way_comparison.txt | strict | 8.50 +- 0.62 / 8.53 +- 0.65 / 8.39 +- 0.67 | | | |

All ages equal the age_table.png / CONTEXT values. The M15 Ying-isochrone fit is not in age_table.py; it is added from
the CONTEXT table (whole grid). NGC 6791 rows are fits of the DSEP 8.3 Gyr mock CMD, not of the real stars; the real-data
age is Dufresne et al. 2026 (8.37 +- 0.70 sCMD; L9).

## 3. Row list: `lit_ages.csv` (217 rows; built by `S2_scripts/build_rows.py`, also `S2_rows.json`)

- **Ying et al. 2025 rows (13)**: typed from Table 7 (main.tex l.453-508; identical in the published table). His
  distance modulus is mu606 (apparent F606W) and his reddening E68 = E(F606W-F814W) (audit A3 F1/F2), whatever Table 4
  calls them.
- **Our rows (12 GC + 3 NGC 6791 mock)**: from `S2_our_fits.json` (section 2).
- **Literature rows (189 GC incl. 4 CARMA V added by F1 + 34 NGC 6791 + Dufresne et al. 2026 x3)**: every entry of the `ages` lists of L1-L9,
  except their own copies of Ying's and our rows. Values, errors, [Fe/H], distances, reddenings, sources, `where`
  and `verified_in_original` are taken unchanged from the L reports (each L agent read the originals and marked the
  rest unverified). Changes made here:
  - `in_ying2025_table7` recomputed from Table 7 itself. It agrees with the L flags for every row.
  - Gontcharov paper IV (MNRAS 518, 3036) is keyed `Gontcharov+2023a` and paper V (MNRAS 526, 5628) `Gontcharov+2023b`,
    as in Ying's bibliography. (Ying's Table 7 swaps them: section 1.) Wagner-Kaiser et al. 2017 single population
    (MNRAS 468, 1038) is keyed `2017a` and the two-population paper (arXiv:1609.01527) `2017b`.
  - Marin-Franch et al. 2009 relative ages are shown on the ZW scale x 12.8 Gyr: their own D07 zero point,
    12.80 +- 0.17 Gyr (MF09 l.700-711 per L1). The error is the relative error x 12.8. The CG-scale row for NGC 4147
    stays in the CSV but is not drawn, because it equals Forbes & Bridges 2010. De Angeli et al. 2005 values are left
    normalized (`age` empty in the CSV). That paper gives no Gyr scale, and the x 12.8 used in some L reports was the
    L agent's own scaling.
  - Lucertini et al. 2021 (NGC 6362) adopted 12.5 Gyr rather than measuring it. It stays in the CSV but is not drawn
    (`in_png` False).
  - Display cells (`disp_*`) are short forms of the published strings. The `distance_modulus` and `reddening`
    columns keep the L reports' full text with its kind.
- Not included: Ying's Table 6 two-population chi^2 fits for 47 Tuc (P1 11.91 +- 0.86, P2 12.02 +- 0.87; L8). They
  are not Table 7 rows.
- Dufresne et al. 2026 (NGC 6791, arXiv:2605.21682) uses the OG isochrones. Per the audit (as reported by L9), MC
  physics was off in them, and the paper used fehm300 BCs. Its rows are flagged as such.

## 4. Figures (`lit_ages_table.py`, reads only `lit_ages.csv`)

- `lit_ages_table_1.png` (M15, M30), `_2.png` (M55, NGC 4147), `_3.png` (NGC 5053, NGC 5466), `_4.png` (47 Tuc,
  NGC 6362), `lit_ages_table_ngc6791.png`, `lit_ages_refs.png` (90 references, with the clusters each one covers).
- Style as in ../age_table.py: colours INK/MUTED/RULE/BAND, DejaVu Sans, alternating band per cluster, bold cluster
  names. Columns follow Ying's Table 7: Cluster | Age (Gyr) | [Fe/H] | Distance modulus | Reddening | Method
  (Source). Within each cluster, Ying's rows come first (2D KS, Voronoi, DEB), then our fits ("Ours: isochrones (N
  sets)"), then a thin rule, then the literature by year.
- Markers: † cited in Ying 2025 Table 7; * relative age (normalized, or scaled to Gyr); c compilation; u not read in
  the original. Superscript letters on Ying's and our ages:
  - a: NGC 5053 fiducial-line file (F03);
  - b: 47 Tuc / M15 2D-KS rows not reproducible (F24, F25);
  - d: M55 E floor (F06);
  - e: our box-corner / age-ceiling fits for M30, M55 and M15 W (F01, F06);
  - m: NGC 6791 mock;
  - g: Dufresne+2026 modulus written as (m-M)_V in the paper, shown as (m-M)_G (A3 F10).
- Footnotes on every page give the conventions: Ying's and our moduli are apparent F606W, and E = E(F606W-F814W). The
  other rows state their kind in the cell.
- I read every PNG. I fixed hyphens that had been turned into minus signs inside names, a mathtext double
  substitution, raw underscores in the footnotes, and a clipped clusters column in the reference list. The final
  PNGs have no overlap or clipping, and the table text is 10 pt at 150 dpi on a 17-inch-wide page.

## 5. The table (markdown copy of the PNGs; full fields in lit_ages.csv; regenerated by F1 with S2_scripts/md_table.py)

| cluster | age (Gyr) | mark | [Fe/H] | distance modulus | reddening | method (source) | verified in original |
|---|---|---|---|---|---|---|---|
| M15 | 13.39 ± 0.39 | b | -2.30 ± 0.07 | 15.49 ± 0.03 | 0.08 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 13.23 ± 0.51 |  | -2.31 ± 0.09 | 15.45 ± 0.03 | 0.08 ± 0.01 | Ying et al. 2025: Voronoi binning | yes |
|  | 14.21 ± 0.18 |  | -2.29 ± 0.07 | 15.55 ± 0.02 | 0.093 ± 0.007 | Ours: DSEP4, Monte Carlo on (500 sets) | yes |
|  | 15.83 ± 0.14 | e | -2.38 ± 0.07 | 15.32 ± 0.02 | 0.082 ± 0.002 | Ours: W v1.4 (984 sets) | yes |
|  | 12.57 ± 0.78 |  | -2.23 ± 0.10 | 15.47 ± 0.08 | 0.073 ± 0.017 | Ours: Ying's isochrones, our pipeline (500 sets) | yes |
|  | 13.2 ± 1.5 | u |  | d 9.98 kpc (kinematic) | — | RR Lyrae M_V + models (McNamara et al. 2004) | no |
|  | norm. 0.94 ± 0.08 (ZW) | * | -2.13 | — | — | relative ΔV(TO-HB), normalized (no Gyr scale) (DeAngeli et al. 2005) | yes |
|  | 12.80 ± 0.51 (1.00 × 12.8) | * | -1.91 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 13.25 ± 1.00 |  | -2.40 | (m-M)_814 15.40 | E(606-814) 0.083 | isochrone fit; DSEP (Dotter et al. 2010) | yes |
|  | 12.93 | * | -2.02 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 12.75 ± 0.25 | † | -2.33 | ZAHB distance | E(B-V) SFD98 | ΔV(TO-HB) + CMD, ZAHB distance; VR (VandenBerg et al. 2013) | yes |
|  | 13.0 ± 1.0 | † | -2.10 | (m-M)_V 15.4 ± 0.1 | E(V-I) 0.14 ± 0.02 | isochrone fit; DSEP (Feuillet et al. 2014) | yes |
|  | 12.9 ± 2.6 |  | -2.40 | mu0 15.14 (adopt.) | E(B-V) 0.08 | MSTO; VR (Monelli et al. 2015) | yes |
|  | 13.3 ± 1.1 |  | -2.40 | mu0 15.14 (adopt.) | E(B-V) 0.08 | MS knee; VR (Monelli et al. 2015) | yes |
|  | ~12.5 ([O/Fe] 0.6) |  | -2.30 | (m-M)_V 15.42 | E(B-V) 0.100 | isochrone + ZAHB (TO needs 0.032 mag blue shift); VR (VandenBerg et al. 2016) | yes |
|  | 12.1 ± 1.1 |  | -2.37 | (m-M)_F606W 15.74 ± 0.10 | E(B-V) 0.11 | MC isochrones, HST-FGS subdwarf distance + SGB; MC DSEP (Chaboyer et al. 2017) | yes |
|  | 12.6 ± 1.3 |  | -2.33 | (m-M)_V 15.69 ± 0.10 | E(B-V) 0.11 | MC isochrones, subdwarf MS fitting + SGB; MC DSEP (O'Malley et al. 2017) | yes |
|  | 13.499 +0.001/-0.005 |  | -2.37 | (m-M)_V 15.431 | A_V 0.294 | BASE-9 single population (at 13.5 Gyr grid ceiling); DSEP (Wagner-Kaiser et al. 2017a) | yes |
|  | 12.856 +0.027/-0.028 |  | -2.37 | (m-M)_V 15.472 | A_V 0.317 | BASE-9 two populations; DSEP (Wagner-Kaiser et al. 2017b) | yes |
|  | 12.98 ± 0.51 | c | -2.25 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 13.28 +0.82/-0.71 |  | -2.36 | d 11.25 +0.22/-0.33 kpc | A_V 0.25 | Bayesian full CMD; DSEP (Valcin et al. 2020) | yes |
|  | 13.743 ± 0.551 |  | -2.33 | d 10.689 ± 0.091 kpc | E(B-V) 0.089 ± 0.016 | hierarchical Bayesian; DSEP (Valcin et al. 2025) | yes |
|  | 13.34 +0.36/-0.27 |  |  | (m-M) 15.08 ± 0.01 | E(B-V) 0.08 ± 0.00 | Bayesian isochrone fit; BaSTI (Aguado-Agelet et al. 2026) | yes |
| M30 | 12.57 ± 0.54 |  | -2.20 ± 0.10 | 14.81 ± 0.06 | 0.03 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 12.62 ± 0.59 |  | -2.23 ± 0.11 | 14.82 ± 0.05 | 0.03 ± 0.01 | Ying et al. 2025: Voronoi binning | yes |
|  | 16.36 ± 0.39 | e | -2.42 ± 0.09 | 14.61 ± 0.02 | 0.010 ± 0.007 | Ours: W v1.4 (986 sets) | yes |
|  | 16 ± 2 | u |  | (m-M)_V 14.65 | E(B-V) 0.05 | LF/isochrone fit (Piotto et al. 1990) | no |
|  | 12.3 |  | -1.88 | (m-M)_V 14.88 | E(B-V) 0.039 | M_V(TO) at Hipparcos-subdwarf distance (Carretta et al. 2000) | yes |
|  | 11.9 ± 1.4 (CG) |  | -1.92 | — | — | relative-to-absolute TO/HB method (Salaris & Weiss 2002) | yes |
|  | norm. 1.08 ± 0.06 (ZW) | * | -2.05 | — | — | relative ΔV(TO-HB), normalized (no Gyr scale) (DeAngeli et al. 2005) | yes |
|  | 12.93 ± 0.51 (1.01 × 12.8) | * | -2.05 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 13.25 ± 1.00 |  | -2.40 | (m-M)_814 14.82 | E(606-814) 0.053 | isochrone fit; DSEP (Dotter et al. 2010) | yes |
|  | 12.93 | * | -1.92 | — | — | MF09 (CG scale) × 12.8 Gyr (Forbes & Bridges 2010) | yes |
|  | 13.0 ± 1.0 | † | -2.01 | mu0 14.60 (RR Lyrae) | E(B-V) 0.03 | isochrone fit by eye; VR (Kains et al. 2013) | yes |
|  | 13.00 ± 0.25 |  | -2.33 | ZAHB distance | E(B-V) SFD98 | ΔV(TO-HB) / isochrone + ZAHB; VR (VandenBerg et al. 2013) | yes |
|  | 13.4 |  | -2.30 | (m-M)_V 14.73 | E(V-I) 0.037 | isochrone fit for Teff scale; VR (Gruyters et al. 2016) | yes |
|  | 12.2 ± 1.2 |  | -2.27 | (m-M)_F606W 15.02 ± 0.10 | E(B-V) 0.05 | MC isochrones, HST-FGS subdwarf distance + SGB; MC DSEP (Chaboyer et al. 2017) | yes |
|  | 12.7 ± 1.3 |  | -2.33 | (m-M)_V 14.88 ± 0.11 | E(B-V) 0.05 | MC isochrones, subdwarf MS fitting + SGB; MC DSEP (O'Malley et al. 2017) | yes |
|  | 13.499 +0.001/-0.005 |  | -2.27 | (m-M)_V 14.769 | A_V 0.172 | BASE-9 single population (at 13.5 Gyr grid ceiling); DSEP (Wagner-Kaiser et al. 2017a) | yes |
|  | 12.811 +0.029/-0.026 |  | -2.27 | (m-M)_V 14.827 | A_V 0.171 | BASE-9 two populations; DSEP (Wagner-Kaiser et al. 2017b) | yes |
|  | 13.06 ± 0.52 | c | -2.22 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 13.50 ± 0.50 |  | -2.27 | (m-M)_V 14.64 | E(B-V) 0.03 | isochrone fit (Tailo et al. 2020) | yes |
|  | 12.82 +0.33/-0.50 |  | -2.22 | d 8.96 +0.16/-0.13 kpc | A_V 0.14 +0.02/-0.03 | Bayesian full CMD; DSEP (Valcin et al. 2020) | yes |
|  | 12.80 ± 0.17 ± 0.8 | † | -2.07 | mu0 14.59 ± 0.03 ± 0.07 | E(B-V) 0.045 ± 0.002 ± 0.010 | multi-band isochrone fits; DSEP+BaSTI (Gontcharov et al. 2024) | yes |
|  | 13.05 +0.12/-0.09 |  |  | (m-M) 14.61 | E(B-V) 0.04 ± 0.01 | Bayesian isochrone fit; BaSTI (Aguado-Agelet et al. 2025) | yes |
|  | 13.054 ± 0.645 |  | -2.17 | d 8.444 ± 0.082 kpc | E(B-V) 0.045 ± 0.013 | hierarchical Bayesian; DSEP (Valcin et al. 2025) | yes |
|  | 12.58 ± 0.50 |  | -2.10 | mu0 14.60 ± 0.02 | E(B-V) 0.049 ± 0.011 | isochrone fits; BaSTI (Gontcharov et al. 2026) | yes |
| M55 | 12.22 ± 0.56 | d | -1.77 ± 0.09 | 14.03 ± 0.05 | 0.10 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 15.47 ± 1.20 | e | -1.89 ± 0.10 | 13.85 ± 0.06 | 0.088 ± 0.007 | Ours: W v1.4 (991 sets) | yes |
|  | norm. 1.05 ± 0.12 (ZW) | * | -1.80 | — | — | relative ΔV(TO-HB), normalized (no Gyr scale) (DeAngeli et al. 2005) | yes |
|  | 12.93 ± 0.51 (1.01 × 12.8) | * | -1.58 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 13.50 ± 1.00 |  | -1.80 | (m-M)_814 13.88 | E(606-814) 0.113 | isochrone fit; DSEP (Dotter et al. 2010) | yes |
|  | 12.29 | * | -1.54 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 13.00 ± 0.25 |  | -1.93 | ZAHB distance | E(B-V) SFD98 | isochrone TO/SGB fit at ZAHB distance; VR (VandenBerg et al. 2013) | yes |
|  | 13.3–14.7 (range) |  | -2.00 | (m-M)_V 13.94 ± 0.05 | E(B-V) 0.115 | DEB V54 mass-radius / mass-luminosity; DSEP+VR (Kaluzny et al. 2014) | yes |
|  | 11.9 ± 1.4 |  | -1.96 | (m-M)_F606W 14.35 ± 0.11 | E(B-V) FIR 0.14 | MC isochrones, HST-FGS subdwarf distance + SGB; MC DSEP (Chaboyer et al. 2017) | yes |
|  | 11.4 ± 1.4 |  | -1.93 | (m-M)_V 14.19 ± 0.11 | E(B-V) 0.14 | MC isochrones, subdwarf MS fitting + SGB; MC DSEP (O'Malley et al. 2017) | yes |
|  | 12.782 +0.034/-0.034 |  | -1.94 | (m-M)_V 14.068 | A_V 0.392 | BASE-9 two-population Bayesian; DSEP (Wagner-Kaiser et al. 2017b) | yes |
|  | 12.9 ± 0.8 | † | -1.85 | (m-M)_V 13.95 ± 0.05 | E(B-V) 0.12-0.125 | TO fit at HB/RR-model distance; VR (VandenBerg & Denissenkov 2018) | yes |
|  | 12.93 ± 0.51 | c | -1.76 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 13.25 ± 0.50 |  | -1.94 | (m-M)_V 13.89 | E(B-V) 0.08 | best-fit isochrone (HB mass-loss study); BaSTI (Tailo et al. 2020) | yes |
|  | 13.93 +0.50/-0.58 |  | -1.80 | d 5.49 kpc | A_V 0.28 | Bayesian full-CMD; DSEP (Valcin et al. 2020) | yes |
|  | 13.0 ± 0.1 ± 0.8 | † | -1.78 | mu0 13.60 ± 0.01 ± 0.07 | E(B-V) 0.118 | isochrone fits to 14 optical CMDs; DSEP+BaSTI (Gontcharov et al. 2023b) | yes |
|  | 12.820 ± 0.721 |  | -1.77 | d 5.334 ± 0.042 kpc | E(B-V) 0.117 ± 0.016 | hierarchical Bayesian CMD; DSEP (Valcin et al. 2025) | yes |
|  | 13 (visual) |  | -1.90 | mu0 13.65 (adopt.) | E(B-V) 0.11 (adopt.) | visual CMD comparison; GARSTEC (GASTAG isochrones 2026) | yes |
|  | 12.42 ± 0.50 |  | -1.83 | mu0 13.62 ± 0.03 | E(B-V) 0.130 ± 0.020 | isochrone fits; BaSTI (Gontcharov et al. 2026) | yes |
| NGC 4147 | 12.48 ± 0.54 |  | -1.74 ± 0.10 | 16.48 ± 0.03 | 0.01 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 13.89 ± 1.59 |  | -1.78 ± 0.11 | 16.39 ± 0.09 | 0.008 ± 0.008 | Ours: W v1.4 (983 sets) | yes |
|  | 12.55 ± 0.79 |  | -1.78 ± 0.10 | 16.47 ± 0.04 | 0.010 ± 0.008 | Ours: Ying's isochrones, our pipeline (977 sets) | yes |
|  | norm. 1.03 ± 0.08 (ZW) | * | -1.77 | — | — | relative ΔV(TO-HB), normalized (no Gyr scale) (DeAngeli et al. 2005) | yes |
|  | 11.90 ± 0.51 (0.93 × 12.8) | * | -1.55 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 12.75 ± 0.75 |  | -1.70 | (m-M)_814 16.48 | E(606-814) 0.018 | isochrone fit to MS-SGB-RGB; DSEP (Dotter et al. 2010) | yes |
|  | 11.39 | * | -1.50 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 12.25 ± 0.25 | † | -1.78 | ZAHB distance | E(B-V) SFD/Harris | ΔV(TO-HB) + CMD, ZAHB distance; VR (VandenBerg et al. 2013) | yes |
|  | 13.261 +0.077/-0.071 | u | -1.80 | (m-M)_V 16.444 ± 0.006 | A_V 0.113 ± 0.003 | BASE-9 Bayesian single-population fit; DSEP (Wagner-Kaiser et al. 2017a) | no |
|  | 12.13 ± 0.46 | c | -1.66 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 12.58 |  |  | (m-M)_V 16.40 | E(B-V) 0.06 | isochrone fit; PARSEC (Lata et al. 2019) | yes |
|  | 13.02 +0.50/-0.33 |  | -1.77 | d 19.58 ± 0.34 kpc | A_V 0.04 ± 0.02 | Bayesian full-CMD fit; DSEP (Valcin et al. 2020) | yes |
|  | 14 (visual) |  |  | (m-M) 16.35 | E(B-R) 0.02 | visual isochrone overlay; BaSTI (Sagar et al. 2022) | yes |
|  | 11.0 ± 0.4 |  | -1.80 | d 18.5 ± 0.6 kpc | SFD98 | chi2 + Monte Carlo isochrone fit; PARSEC (Zhang et al. 2024) | yes |
|  | 11.065 ± 0.706 |  | -1.71 | d 18.569 ± 0.198 kpc | E(B-V) 0.032 ± 0.012 | hierarchical Bayesian full-CMD fit; DSEP (Valcin et al. 2025) | yes |
|  | 13.06 +0.13/-0.30 |  |  | (m-M) 16.43 ± 0.01 | E(B-V) 0.00 ± 0.01 | Bayesian isochrone fit; BaSTI (Aguado-Agelet et al. 2026) | yes |
| NGC 5053 | 13.14 ± 0.54 | a | -2.31 ± 0.11 | 16.25 ± 0.04 | 0.01 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 13.27 ± 1.68 |  | -2.23 ± 0.14 | 16.26 ± 0.11 | 0.007 ± 0.007 | Ours: W v1.4 (992 sets) | yes |
|  | 12.3 ± 0.7 | *u |  | — | — | relative vertical/horizontal (13.2 Gyr scale) (Rosenberg et al. 1999) | no |
|  | 10.8 ± 0.9 |  | -1.98 | — | — | relative-to-absolute TO/HB method (Salaris & Weiss 2002) | yes |
|  | 12.16 ± 0.51 (0.95 × 12.8) | * | -1.88 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 12.5 ± 2.0 |  | -2.01 | mu0 16.12 (RR Lyrae) | E(B-V) 0.018 | TO alignment of isochrones; VR (Arellano Ferro et al. 2010) | yes |
|  | 13.50 ± 0.75 |  | -2.40 | (m-M)_814 16.32 | E(606-814) 0.021 | isochrone fit MS-SGB-RGB; DSEP (Dotter et al. 2010) | yes |
|  | 12.29 | * | -1.98 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 12.25 ± 0.38 | † | -2.30 | (m-M)_F606W 16.25 | E(B-V) 0.017 | mean of vertical and horizontal methods; VR (VandenBerg et al. 2013) | yes |
|  | 12.3 ± 1.2 |  | -2.25 | (m-M)_F606W 16.47 ± 0.10 | E(B-V) FIR 0.02 | MC isochrones, HST-FGS subdwarf distance + SGB; MC DSEP (Chaboyer et al. 2017) | yes |
|  | 13.2 ± 1.3 |  | -2.30 | (m-M)_V 16.31 ± 0.10 | E(B-V) FIR 0.02 | MC isochrones, subdwarf MS fitting + SGB; MC DSEP (O'Malley et al. 2017) | yes |
|  | 13.493 +0.006/-0.021 | u | -2.27 | (m-M)_V 16.235 | A_V 0.068 | BASE-9 Bayesian; DSEP (Wagner-Kaiser et al. 2017a) | no |
|  | 12.68 ± 0.47 | c | -2.23 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 13.84 +0.50/-0.58 |  | -2.33 | d 17.82 ± 0.29 kpc | A_V 0.02 ± 0.01 | Bayesian full-CMD; DSEP (Valcin et al. 2020) | yes |
|  | ~12.5 ± 2.0 |  | -1.90 | (m-M) 16.16 | E(B-V) 0.0149 | visual isochrone fit; BaSTI (Nikitha et al. 2022) | yes |
|  | 12.70 ± 0.11 ± 0.8 | † | -2.08 | mu0 16.15 ± 0.02 ± 0.07 | E(B-V) 0.017 ± 0.004 ± 0.010 | multi-band isochrone fitting; DSEP+BaSTI (Gontcharov et al. 2024) | yes |
|  | 12.624 ± 0.768 |  | -2.26 | d 17.534 ± 0.209 kpc | E(B-V) 0.025 ± 0.013 | hierarchical Bayesian; DSEP (Valcin et al. 2025) | yes |
|  | 13.18 +0.26/-0.28 |  |  | (m-M) 16.15 +0.02/-0.01 | E(B-V) 0.01 ± 0.01 | Bayesian isochrone fit; BaSTI (Aguado-Agelet et al. 2026) | yes |
|  | 12.42 ± 0.50 |  | -2.22 | mu0 16.20 ± 0.04 | E(B-V) 0.026 ± 0.010 | isochrone refit, variables removed; DSEP+BaSTI (Gontcharov et al. 2026) | yes |
| NGC 5466 | 11.82 ± 0.73 |  | -1.93 ± 0.13 | 16.14 ± 0.06 | 0.02 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 11.36 ± 0.83 |  | -1.84 ± 0.14 | 16.17 ± 0.07 | 0.013 ± 0.009 | Ours: W v1.4 (997 sets) | yes |
|  | 13.0 ± 0.8 | *u | -2.13 | — | — | relative vertical/horizontal (Rosenberg et al. 1999) | no |
|  | 12.2 ± 0.9 (CG) |  | -2.13 | — | — | relative-to-absolute TO/HB method (Salaris & Weiss 2002) | yes |
|  | norm. 1.01 ± 0.06 (ZW) | * | -2.22 | — | — | relative ΔV(TO-HB), normalized (no Gyr scale) (DeAngeli et al. 2005) | yes |
|  | ~12–13 |  | -2.22 | (m-M)_V 16.00 (adopt.) | E(B-V) 0.0 | RGB/MS luminosity function; VR+YY/YREC (Fekadu et al. 2007) | yes |
|  | 13.18 ± 0.64 (1.03 × 12.8) | * | -1.98 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 13.00 ± 0.75 |  | -2.10 | (m-M)_814 16.12 | E(606-814) 0.023 | isochrone fit; DSEP (Dotter et al. 2010) | yes |
|  | 13.57 | * | -2.20 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 12.0 | u | -2.22 | d 16.28 kpc | E(B-V) 0.05 | isochrone fit; DSEP (Paust et al. 2010) | no |
|  | 12.50 ± 0.25 | † | -2.31 | (m-M)_F606W 16.07 | E(B-V) 0.017 | vertical method + ZAHB; VR (VandenBerg et al. 2013) | yes |
|  | 13.9 ± 1.1 |  | -2.31 | (m-M)_F606W 16.24 ± 0.10 | E(B-V) FIR 0.02 | MC isochrones, HST-FGS subdwarf distance + SGB; MC DSEP (Chaboyer et al. 2017) | yes |
|  | 13.4 ± 1.3 |  | -2.31 | (m-M)_V 16.16 ± 0.10 | E(B-V) FIR 0.02 | MC isochrones, subdwarf MS fitting + SGB; MC DSEP (O'Malley et al. 2017) | yes |
|  | 13.410 +0.116/-0.120 | u | -1.98 | (m-M)_V 16.004 | A_V 0.064 | BASE-9 Bayesian; DSEP (Wagner-Kaiser et al. 2017a) | no |
|  | 13.02 ± 0.48 | c | -2.20 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 12.31 +0.60/-0.40 |  | -1.85 | d 16.47 +0.39/-0.17 kpc | A_V 0.00 +0.02 | Bayesian full-CMD; DSEP (Valcin et al. 2020) | yes |
|  | 12.15 ± 0.11 ± 0.8 | † | -1.95 | mu0 15.96 ± 0.01 ± 0.07 | E(B-V) 0.023 ± 0.011 | multi-band isochrone fitting; DSEP+BaSTI (Gontcharov et al. 2024) | yes |
|  | 10.794 ± 0.758 |  | -1.97 | d 16.089 ± 0.148 kpc | E(B-V) 0.031 ± 0.015 | hierarchical Bayesian CMD; DSEP (Valcin et al. 2025) | yes |
|  | 13.17 +0.10/-0.28 |  |  | (m-M) 16.00 +0.01/-0.02 | E(B-V) 0.00 ± 0.01 | Bayesian isochrone fit; BaSTI (Aguado-Agelet et al. 2026) | yes |
|  | 12.00 ± 0.25 |  | -2.00 | mu0 15.98 ± 0.05 | E(B-V) 0.030 ± 0.017 | isochrone fitting; DSEP+BaSTI (Gontcharov et al. 2026) | yes |
| 47 Tuc | 11.76 ± 0.76 | b | -0.77 ± 0.03 | 13.40 ± 0.05 | 0.02 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 11.89 ± 0.84 |  | -0.78 ± 0.04 | 13.37 ± 0.05 | 0.02 ± 0.01 | Ying et al. 2025: Voronoi binning | yes |
|  | 11.36 ± 0.81 |  | -0.77 ± 0.05 | NA | NA | Ying et al. 2025: DEBs | yes |
|  | 11.72 ± 0.66 |  | -0.75 ± 0.04 | 13.39 ± 0.05 | 0.020 ± 0.009 | Ours: DSEP4, Monte Carlo on (996 sets) | yes |
|  | 11.87 ± 0.61 |  | -0.74 ± 0.04 | 13.38 ± 0.05 | 0.024 ± 0.010 | Ours: W v1.4 (687 sets) | yes |
|  | 13 ± 2.5 |  |  | (m-M)_V 13.27 ± 0.14 | E(B-V) 0.04 | WD distance + MSTO (Zoccali et al. 2001) | yes |
|  | 11.2 ± 1.1 |  | -0.66 | (m-M)_V 13.50 ± 0.08 | E(B-V) 0.024 ± 0.004 | MS fitting + MSTO (Gratton et al. 2003) | yes |
|  | 12.29 ± 0.90 (0.96 × 12.8) | * | -0.57 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 12.75 ± 0.50 |  | -0.70 | (m-M)_814 13.30 | E(606-814) 0.023 | isochrone fit; DSEP (Dotter et al. 2010) | yes |
|  | 13.06 | * | -0.78 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 11.25 ± 0.21 ± 0.85 |  | -0.70 | (m-M)_V 13.35 ± 0.08 | E(B-V) 0.04 | DEB V69 mass-luminosity-radius; DSEP (Thompson et al. 2010) | yes |
|  | 9.9 ± 0.7 (95%) |  |  | mu0 13.32 ± 0.09 | E(B-V) 0.04 ± 0.02 | WD cooling sequence (Hansen et al. 2013) | yes |
|  | 11.75 ± 0.25 |  | -0.76 | (m-M)_V 13.35 (DEB) | E(B-V) 0.032 | SGB/TO isochrone fit at EB distance; VR (VandenBerg et al. 2013) | yes |
|  | ~12.0 |  |  | mu0 13.20 | — | WD cooling sequence + population synthesis (Garcia-Berro et al. 2014) | yes |
|  | 12.25–12.75 | u |  | mu0 13.40 ± 0.1 | — | near-IR isochrone fit (Li et al. 2014) | no |
|  | 12.0 | u | -0.76 | (m-M)_V 13.40 | E(B-V) 0.028 | isochrone fit; VR (VandenBerg et al. 2014) | no |
|  | 11.43 +0.4/−0.2 | u |  | (m-M)_V 13.30 | — | WD cooling (Campos et al. 2016) | no |
|  | 11.6 +0.7/-0.7 |  | -0.69 | mu0 13.31 +0.04/-0.05 | E(B-V) 0.04 +0.01/-0.02 | isochrone fit incl. near-IR MS kink; VR (Correnti et al. 2016) | yes |
|  | 11.8 (10.4–13.4) | † | -0.70 | (m-M)_V 13.30 ± 0.06 | E(B-V) 0.03 | self-consistent isochrone fits to CMDs + DEB V69; VR (Brogaard et al. 2017) | yes |
|  | 13.0 |  | -0.70 | (m-M)_V 13.27 | E(B-V) 0.026 | isochrone fit at HB-model distance; VR+MESA (Denissenkov et al. 2017) | yes |
|  | 11.6 ± 2.0 |  | -0.76 | (m-M)_V 13.56 ± 0.20 | E(B-V) 0.03 | MS fitting + SGB; DSEP (O'Malley et al. 2017) | yes |
|  | 13.494 +0.006/-0.022 |  | -0.72 | (m-M)_V 13.378 ± 0.004 | A_V 0.105 ± 0.002 | BASE-9 Bayesian; DSEP (Wagner-Kaiser et al. 2017a) | yes |
|  | 12.0 | u |  | mu0 13.22 | — | isochrone fit; PARSEC (Fu et al. 2018) | no |
|  | 12.0 ± 0.5 |  | -0.72 | mu0 13.29 (EB); CMD fig. 13.224 | E(B-V) 0.03 | DEB M-R (E32, V69) + CMD; DSEP (Thompson et al. 2020) | yes |
|  | 13.54 +1.03/-0.80 |  | -0.81 | d 4.48 +0.08/-0.11 kpc | A_V 0.06 ± 0.03 | Bayesian full-CMD; DSEP (Valcin et al. 2020) | yes |
|  | ~12.5 |  | -0.70 | (m-M)_V ~13.27-13.30 | E(B-V) 0.030 ± 0.01 | isochrone overlays + DEB M-R; VR (VandenBerg et al. 2022) | yes |
|  | 12.42 ± 0.05 ± 0.08 | † | -0.50 | (m-M)_V 13.340 ± 0.003 ± 0.004 | A_V 0.090 ± 0.002 ± 0.028 | BASE-9 Bayesian CMD fit; DSEP (Simunovic et al. 2023) | yes |
|  | 11.8 ± 0.5 |  | -0.70 | mu0 13.29 | E(B-V) 0.024 | WD luminosity function; BaSTI (Salaris et al. 2025) | yes |
|  | 12.924 ± 0.408 |  | -0.80 | d 4.494 ± 0.027 kpc | E(B-V) 0.010 ± 0.006 | hierarchical Bayesian; DSEP (Valcin et al. 2025) | yes |
| NGC 6362 | 11.61 ± 0.98 |  | -1.09 ± 0.04 | 14.69 ± 0.06 | 0.06 ± 0.01 | Ying et al. 2025: 2D KS | yes |
|  | 11.83 ± 0.52 |  | -1.07 ± 0.05 | NA | NA | Ying et al. 2025: DEBs | yes |
|  | 12.47 ± 1.31 |  | -1.06 ± 0.05 | 14.64 ± 0.10 | 0.071 ± 0.014 | Ours: W v1.4 (999 sets) | yes |
|  | 11.0 ± 1.3 (CG) |  | -0.99 | — | — | relative-to-absolute TO/HB method (Salaris & Weiss 2002) | yes |
|  | norm. 0.91 ± 0.04 (ZW) | * | -1.18 | — | — | relative ΔV(TO-HB), normalized (no Gyr scale) (DeAngeli et al. 2005) | yes |
|  | 13.57 ± 0.64 (1.06 × 12.8) | * | -0.96 | — | — | relative MSTO ages (ZW scale) × D07 12.8 Gyr; DSEP (Marin-Franch et al. 2009) | yes |
|  | 12.50 ± 0.50 | † | -1.10 | (m-M)_814 14.55 | E(606-814) 0.070 | isochrone fit; DSEP (Dotter et al. 2010) | yes |
|  | 13.57 | * | -0.99 | — | — | MF09 (CG scale) × 12.8 Gyr; DSEP (Forbes & Bridges 2010) | yes |
|  | 12.50 ± 0.25 |  | -1.07 | ZAHB distance | E(B-V) SFD/Harris | ΔV(TO-HB) + CMD, ZAHB distance; VR (VandenBerg et al. 2013) | yes |
|  | 11.7 ± 0.2 ± 0.85 |  | -1.07 | — (DEB) | E(B-V) 0.075 | DEB V40 mass-radius / mass-luminosity; DSEP (Kaluzny et al. 2015) | yes |
|  | 10.4 ± 0.3 |  | -1.07 | — (DEB) | — | DEB V41 (possible 2nd population / higher Y); DSEP (Kaluzny et al. 2015) | yes |
|  | 12.5 ± 0.75 |  | -1.07 | (m-M)_V 14.72 | E(B-V) 0.061 | CMD fit (MS/TO weighted); DSEP (Kaluzny et al. 2015) | yes |
|  | 11.4 ± 2.0 |  | -1.07 | (m-M)_V 14.76 ± 0.19 | E(B-V) 0.07 | SGB magnitude at MS-fitting distance; MC DSEP (O'Malley et al. 2017) | yes |
|  | 13.497 +0.003/-0.011 |  | -0.99 | (m-M)_V 14.749 | A_V 0.305 | BASE-9 Bayesian single population; DSEP (Wagner-Kaiser et al. 2017a) | yes |
|  | 12.818 +0.033/-0.039 |  | -1.17 | (m-M) 14.823 | A_V 0.268 | BASE-9 two populations; DSEP (Wagner-Kaiser et al. 2017b) | yes |
|  | 12.8 ± 1.0 |  | -1.00 | mu0 14.48 | E(B-V) 0.040 | χ² isochrone fit (DSED; BaSTI no-diff. 14.3-14.8); DSEP+BaSTI (Kerber et al. 2018) | yes |
|  | 12.4 ± 0.8 | † | -0.90 | (m-M)_V 14.56 ± 0.05 | E(B-V) 0.070 (adopt.) | TO fit at HB-model distance, EB checks; VR (VandenBerg & Denissenkov 2018) | yes |
|  | 12.86 ± 0.44 | c | -1.05 | — | — | mean of FB10, D10, VdB13 (Kruijssen et al. 2019) | yes |
|  | 13.60 +0.47/-0.52 |  | -1.08 | (m-M)_V 14.49 ± 0.03 | E(B-V) 0.04 ± 0.01 | Bayesian SIRIUS fit; DSEP+BaSTI (Oliveira et al. 2020) | yes |
|  | 13.58 +0.82/-0.61 |  | -1.11 | d 7.69 +0.18/-0.08 kpc | A_V 0.16 ± 0.02 | Bayesian full CMD; DSEP (Valcin et al. 2020) | yes |
|  | 11.8 (overlay) |  | -0.94 | (m-M)_V ~14.56-14.60 | E(B-V) 0.07-0.08 | isochrone overlay, new BCs; VR (VandenBerg et al. 2022) | yes |
|  | 12.00 ± 0.10 ± 0.8 | † | -1.04 | mu0 14.45 ± 0.01 ± 0.04 | E(B-V) 0.056 ± 0.01 ± 0.02 | multi-band isochrone-to-fiducial fits; DSEP+BaSTI (Gontcharov et al. 2023a) | yes |
|  | 13.86 +0.33/-0.36 |  | -0.92 | mu0 14.43 ± 0.01 | E(B-V) 0.07 ± 0.01 | Bayesian isochrone fit; BaSTI (Ceccarelli et al. 2025) | yes |
|  | 12.618 ± 0.832 |  | -1.02 | d 7.636 ± 0.063 kpc | E(B-V) 0.070 ± 0.015 | hierarchical Bayesian; DSEP (Valcin et al. 2025) | yes |
|  | 11.92 ± 0.25 |  | -1.03 | mu0 14.44 ± 0.04 | E(B-V) 0.074 ± 0.033 | isochrone refit, variables removed; DSEP+BaSTI (Gontcharov et al. 2026) | yes |
| NGC 6791 | 8.46 ± 0.66 | g | 0.28 | (m-M)_G 13.333 ± 0.058 | E(B-V) 0.183 ± 0.024 | sCMD 2D KS × DEB; OG isochrones, MC physics off per audit (Dufresne et al. 2026) | yes |
|  | 8.37 ± 0.70 | g | 0.28 | (m-M)_G 13.337 ± 0.062 | E(B-V) 0.182 ± 0.026 | sCMD 2D KS only; OG isochrones (Dufresne et al. 2026) | yes |
|  | 8.38 ± 0.78 | g | 0.28 | — | — | DEBs V18, V20 only; OG isochrones (Dufresne et al. 2026) | yes |
|  | 8.50 ± 0.62 | m |  | — | — | Ours, mock CMD (input 8.3): OG isochrones (377 sets) | yes |
|  | 8.53 ± 0.65 | m |  | — | — | Ours, mock CMD (input 8.3): DSEP3 (dsepX_fixed), physics on (390 sets) | yes |
|  | 8.39 ± 0.67 | m |  | — | — | Ours, mock CMD (input 8.3): W v1.4 (411 sets) | yes |
|  | 10 | u | 0.19 | (m-M)_V 12.96 | E(B-V) 0.10 | isochrone (Montgomery et al. 1994) | no |
|  | 7.2 | u | 0.30 | mu0 12.97 | E(B-V) 0.17 | RC/MS (Kaluzny & Rucinski 1995) | no |
|  | 10 ± 0.5 | u | 0.35 | (m-M)_V 13.49-13.70 | E(B-V) 0.19-0.24 | RC/isochrone (Tripicco et al. 1995) | no |
|  | 8.0 ± 0.5 |  | 0.40 | (m-M)_V 13.42 | E(B-V) 0.10 | BV+VI isochrone fit (Chaboyer et al. 1999) | yes |
|  | 12 | u | 0.30 | mu0 12.79 | E(B-V) 0.09 | isochrone (Stetson et al. 2003) | no |
|  | ~2.4 (WD) |  | 0.26 | (m-M)_606 13.44 | E(606-814) 0.14 | WD cooling sequence (superseded) (Bedin et al. 2005) | yes |
|  | 8 | u | 0.40 | mu0 12.96 | E(B-V) 0.13 | isochrone; YY/YREC (Carney et al. 2005) | no |
|  | 9 | u |  | mu0 13.0 | E(B-V) 0.15 | isochrone (King et al. 2005) | no |
|  | 8.0 ± 1.0 | u | 0.39 | mu0 13.07 ± 0.05 | E(B-V) 0.09 ± 0.01 | isochrone; PARSEC+YY/YREC (Carraro et al. 2006) | no |
|  | 7.0 ± 1.0 |  | 0.45 | (m-M) 13.60 ± 0.15 | E(B-V) 0.155 ± 0.016 | isochrone comparison; PARSEC+YY/YREC (Anthony-Twarog et al. 2007) | yes |
|  | 8.5 |  | 0.37 | mu0 13.0 | E(B-V) 0.14 | isochrone fit; VR (Kalirai et al. 2007) | yes |
|  | ~8 (TO) |  | 0.40 | (m-M)_V 13.50 | E(B-V) 0.17 | TO isochrone fit; BaSTI (Bedin et al. 2008) | yes |
|  | ~6 or ~4 (WD) |  | 0.40 | (m-M)_V 13.50 | E(B-V) 0.17 | WD cooling LF (superseded) (Bedin et al. 2008) | yes |
|  | 7.7 ± 0.5 |  | 0.40 | (m-M)_V 13.46 | E(B-V) 0.15 | V20 mass-radius; VR (Grundahl et al. 2008) | yes |
|  | 8.2 ± 0.5 |  | 0.40 | (m-M)_V 13.46 | E(B-V) 0.15 | V20 mass-radius; YY/YREC (Grundahl et al. 2008) | yes |
|  | 9.0 ± 0.5 |  | 0.40 | (m-M)_V 13.46 | E(B-V) 0.15 | V20 mass-radius; BaSTI (Grundahl et al. 2008) | yes |
|  | ~8 (WD) |  | 0.40 | (m-M)_606 13.44 | — | WD cooling with ²²Ne sedimentation (Garcia-Berro et al. 2010) | yes |
|  | 8.0 +0.8/−0.6 (YY) |  | 0.29 | mu0 13.11 ± 0.06 | E(B-V) 0.16 | grid-based asteroseismology; YY/YREC (Basu et al. 2011) | yes |
|  | 7.0 (superseded) |  | 0.29 | (m-M)_V 13.51 | E(B-V) 0.160 | EB M-R (Brogaard et al. 2011) | yes |
|  | 8.3 ± 0.3 (+0.7 CNO) |  | 0.35 | (m-M)_V 13.51 ± 0.06 | E(B-V) 0.14 ± 0.02 | EB mass-radius + SGB V magnitude; DSEP+VR (Brogaard et al. 2012) | yes |
|  | 4.42 (log t 9.645) | u | 0.00 | d 4926 pc | — | isochrone fit (photometry above TO) (Kharchenko et al. 2013) | no |
|  | 8.5 (AGS09) |  | 0.30 | (m-M)_V 13.55 | E(B-V) 0.14 | isochrone fit V; VR (VandenBerg et al. 2014) | yes |
|  | 8.0 (GS98) |  | 0.35 | (m-M)_V 13.55 | E(B-V) 0.14 | isochrone fit; VR (VandenBerg et al. 2014) | yes |
|  | 9.5 ± 0.3 (no diffusion) |  | 0.42 | mu0 13.04 ± 0.08 | E(B-V) 0.105 ± 0.014 | MS fitting + isochrone age; YY/YREC (An et al. 2015) | yes |
|  | 10.1 ± 0.9 |  | 0.38 | mu0 13.11 ± 0.03 | — | grid asteroseismology (disputed, Brogaard+2021); BaSTI (Kallinger et al. 2018) | yes |
|  | 8.2 ± 0.3 |  |  | — | — | individual-mode asteroseismology; MESA (McKeever et al. 2019) | yes |
|  | 8.5 ± 1.1 |  |  | — | — | EB modelling; MESA (McKeever et al. 2019) | yes |
|  | 6.31 (log t 9.80) |  |  | (m-M) 13.13 | A_V 0.70 | ANN on Gaia DR2 (unreliable here) (Cantat-Gaudin et al. 2020) | yes |
|  | 8.3 ± 0.3 |  | 0.35 | (m-M)_V 13.51 | — | EB + SB2 subgiant V56; VR (Brogaard et al. 2021) | yes |
|  | 7.23 ± 0.62 (log t 9.859) |  | 0.40 | d 4447 ± 103 pc | A_V 0.313 | isochrone fit; PARSEC (Dias et al. 2021) | yes |
|  | 3.8 (log t 9.58) |  |  | (m-M) 13.13 | A_V 0.654 | NN on Gaia DR3 CMD (unreliable here); PARSEC (Hunt & Reffert 2023) | yes |
|  | 8.5–9 (WD) |  | 0.30 | (m-M)_V 13.50 | E(B-V) 0.15 | WD LF with ²²Ne distillation; BaSTI (Salaris et al. 2024) | yes |
|  | 8.2 ± 0.5 | u |  | (m-M) ~13.1 | E(BP-RP) 0.22 ± 0.04 | isochrone fit; PARSEC (Ahmed et al. 2025) | no |
|  | 8.0 |  | 0.30 | mu0 13.05 | A_G 0.65 | chi2 MS isochrone fit; PARSEC (Chi et al. 2026) | yes |

## 6. Takeaways per cluster

Statistics come from `S2_scripts/lit_stats.py`. They use literature rows that are absolute, independent (no
relative-scaled ages or compilations) and have a numeric age. Medians and ranges are descriptive, not weighted.
"Lit." below means those rows.

- **M15** (n = 14; median 13.10, IQR 12.75-13.30; since 2010 mean 13.01, sd 0.43).
  - Ying's 2D KS age, 13.39 +- 0.39, sits at the upper end: 12 of 14 literature ages are lower. His Voronoi age,
    13.23, is near the middle. CARMA V (BaSTI, same ACS data) gives 13.34 +0.36/-0.27, close to Ying's.
  - His 2D-KS row cannot be reproduced from his files (F25). A replica of his code gives 13.2.
  - Our DSEP4 fit (14.21 +- 0.18) is older than every literature age. W (15.83) is far older still and is a
    corner/ceiling fit (F01, F06).
  - Our pipeline with Ying's isochrones gives 12.57 +- 0.78, on the young side.
  - The highest literature ages are Valcin+2025 (13.74, with a BV21 distance prior) and Wagner-Kaiser+2017a (13.5,
    at its grid ceiling). The lowest is Chaboyer+2017 (12.1).
- **M30** (n = 17; median 13.00; since 2010 mean 12.98, sd 0.35, a tight cluster of values from 12.6 to 13.5).
  - Ying, 12.57 / 12.62, is on the young side: 3 of 17 are lower.
  - Our W 16.36 is older than every literature age, including Piotto+1990's 16 +- 2 (1990, abstract only). It is a
    box-bottom / ceiling fit (F01, F06).
- **M55** (n = 13; median 13.00, sd 0.70).
  - Ying, 12.22, is at the young end. Only O'Malley+2017 (11.4) and Chaboyer+2017 (11.9) are younger.
  - His age is held young by his E >= 0.08 floor. His own wide-box run gives 14.1 +- 1.6 (F06), which would sit at the
    top of the literature.
  - Our W 15.47 is above everything: the oldest literature value is Kaluzny+2014's DEB range of 13.3-14.7. It is a
    corner/ceiling fit.
- **NGC 4147** (n = 9; median 12.75, sd 0.93; few studies, several of low quality).
  - Ying, 12.48, and our pipeline with his isochrones, 12.55, are both central to young-central.
  - W, 13.89 +- 1.59, is high: 8 of 9 are lower, and only Sagar+2022's visual 14 is higher.
  - New CARMA V: 13.06 +0.13/-0.30 at DM 16.43 and E(B-V) 0.00, i.e. at a true modulus 0.14 mag beyond our literature
    centre (16.29) and 2 sigma below our E(B-V) 0.021: like Ying's fit (mu606 16.48), a long-distance isochrone solution.
- **NGC 5053** (n = 13; median 12.62; CARMA V 13.18 +0.26/-0.28 now in the list).
  - Ying's published 13.14 is upper-middle. His real 2D-KS value, ~11.9 (F03), would sit lower-middle: below
    VandenBerg+2013 (12.25), Gontcharov 2024/2026 (12.70 / 12.42) and Valcin+2025 (12.62), and above Salaris &
    Weiss 2002 (10.8).
  - Our W 13.27 +- 1.68 is in the upper part (10 of 13 are lower), but within the spread of Dotter+2010 (13.5),
    CARMA V (13.18) and Valcin+2020 (13.84).
- **NGC 5466** (n = 13; median 12.50).
  - Ying (11.82) and our W (11.36) both sit at the young end. Only Valcin+2025 (10.79) is younger.
  - Ours and Ying agree with each other, but both are 0.7-1.1 Gyr below the median. CARMA V gives 13.17 +0.10/-0.28
    (BaSTI, DM 16.00, E(B-V) 0.00), 1.3-1.8 Gyr older than both.
- **47 Tuc** (n = 22; median 12.00, IQR 11.60-12.75).
  - All of Ying's values (2D KS 11.76, Voronoi 11.89, DEB 11.36) and ours (DSEP4 11.72, W 11.87) are central to
    young-central.
  - They agree with the ages that are largely independent of isochrone fitting: DEBs (Thompson+2020 12.0 +- 0.5,
    Thompson+2010 11.25, Brogaard+2017 11.8) and WD cooling (Salaris+2025 11.8 +- 0.5, Garcia-Berro+2014 ~12; Hansen+2013
    9.9 is the outlier).
  - Simunovic+2023, cited by Ying, is higher at 12.42 +- 0.05 +- 0.08. Ying's 2D-KS row itself cannot be reproduced
    (F24).
- **NGC 6362** (n = 18; median 12.50).
  - Ying's 2D KS (11.61) and DEB (11.83) ages are on the young side: 3 of 18 and 5 of 18 are lower.
  - Our W 12.47 +- 1.31 is at the median.
  - Ying's DEB age uses the same V40/V41 binaries as Kaluzny+2015 (V40 11.7 +- 0.2 +- 0.85, V41 10.4). They are not
    independent.
  - The BaSTI-based ages are the oldest: Ceccarelli+2025 13.86 and Kerber+2018 BaSTI 14.3-14.8, both without diffusion.
- **NGC 6791** (not in Ying 2025; n = 34; since 2010 median 8.1).
  - Dufresne+2026 (8.37-8.46, real data, OG isochrones, MC physics off per audit) agrees with the DEB and
    asteroseismic ages: Brogaard+2012/2021 8.3 +- 0.3, McKeever+2019 8.2 +- 0.3, Grundahl+2008 7.7-9.0 depending on
    the models.
  - Our three mock-recovery rows (8.39-8.53) recover the 8.3 Gyr input. They test the pipeline, not the age.
  - The neural-network catalogue ages (3.8-6.3) and the old WD ages (2.4, 4-6) are unreliable or superseded.

**Overall.**
- Ying's ages lie at or below the literature median in 6 of 8 clusters (M30, M55, NGC 4147, NGC 5466, 47 Tuc,
  NGC 6362). They lie above it only for M15 and NGC 5053, and both of those rows are flagged by the audit (F25, F03).
- Our W ages are above every literature value for M15, M30 and M55, and those three are the corner/ceiling fits. W is
  high for NGC 4147, upper-middle for NGC 5053, low for NGC 5466, and central for 47 Tuc and NGC 6362.
- Our DSEP4 47 Tuc fit is central. Our DSEP4 M15 fit is older than all the literature.

## 7. Which literature ages share data or models with whom

- **Data.** Most absolute GC ages use the same HST ACS GCS (Sarajedini et al. 2007) F606W/F814W photometry as Ying and
  we do:
  - Dotter+2010;
  - VandenBerg+2013;
  - Marin-Franch+2009 (and from it Forbes & Bridges 2010 and Kruijssen+2019);
  - Wagner-Kaiser+2017a;
  - Valcin+2020/2025;
  - O'Malley+2017 and Chaboyer+2017;
  - Gontcharov+2023-2026, among many other bands.

  Agreement with these tests the models and the method, not the data. Rows from different data: ground-based
  (Kains+2013, Arellano Ferro+2010, Kaluzny+2015 CMD, Feuillet+2014, Rosenberg+1999, Salaris & Weiss 2002), HUGS UV
  (Wagner-Kaiser+2017b, Tailo+2020, Ceccarelli/Aguado-Agelet CARMA), near-IR (Correnti+2016, Monelli+2015,
  Simunovic+2023), JWST (Salaris+2025), DEB light curves and spectra (Kaluzny 2014/2015, Thompson 2010/2020).
- **Models.**
  - **DSEP family**, the same code as Ying, our DSEP4 and the W emulator: Dotter+2010, Marin-Franch+2009's D07 zero
    point, Wagner-Kaiser+2017a/b (BASE-9 with DSED), Valcin+2020/2025 (DSED), Thompson+2010/2020, Kaluzny+2014/2015,
    Feuillet+2014, half of Gontcharov's fits, and the Monte Carlo isochrones of O'Malley+2017 and Chaboyer+2017. The
    last two come from the same group: they are the predecessors of Ying's method, with subdwarf-parallax distances.
  - **Victoria-Regina** (VandenBerg et al.; independent code): VandenBerg+2013/2014/2016/2022, VandenBerg &
    Denissenkov 2018, Kains+2013, Brogaard+2017, Correnti+2016, Denissenkov+2017, Monelli+2015, Gruyters+2016,
    Arellano Ferro+2010.
  - **BaSTI**: Gontcharov (with DSED), CARMA (Ceccarelli+2025, Aguado-Agelet+2025), Tailo+2020, Kerber/Oliveira (with
    DSED), Salaris+2025 (WD).
  - **PARSEC**: Zhang+2024, Lata+2019, Fu+2018.
- **Not independent.**
  - Kruijssen+2019 is the mean of FB10, D10 and VdB13.
  - Forbes & Bridges 2010 is MF09 (CG scale) x 12.8.
  - Valcin+2025 uses BV21 distances as priors, and BV21's means for NGC 4147, 5053, 5466 and M15 lean on literature
    distances (CONTEXT).
  - Ying's Table 7 literature rows are a subset (VandenBerg+2013, VandenBerg & Denissenkov 2018, Gontcharov, Dotter
    2010, Kains 2013, Feuillet 2014, Brogaard 2017, Simunovic 2023).
- **Grid-ceiling values.** Wagner-Kaiser+2017a single-population ages of 13.49-13.50 (M15, M30, NGC 5053, 47 Tuc,
  NGC 6362) sit at their 13.5 Gyr grid ceiling. This is the same artefact as our W corner fits, so they are not
  measurements either.
- **Independent of CMD-isochrone fitting.**
  - 47 Tuc: WD cooling (Hansen 2013, Garcia-Berro 2014, Salaris 2025, Campos 2016) and DEBs (Thompson, Brogaard).
  - NGC 6362 and M55: DEBs (Kaluzny 2015, 2014), still model-dependent.
  - NGC 6791: DEBs and asteroseismology.

## 8. Caveats

- Literature values are copied from the L1-L9 reports. They were read in the originals except rows marked `u` /
  `verified_in_original` = False:
  - Wagner-Kaiser+2017a for NGC 4147, NGC 5053 and NGC 5466 (rows commented out in the arXiv source);
  - Piotto+1990;
  - Rosenberg+1999;
  - Paust+2010;
  - McNamara+2004;
  - Campos+2016, Fu+2018, Li+2014;
  - VandenBerg+2014 (47 Tuc);
  - Ahmed+2025, Kharchenko+2013, and the Wu+2014-compiled NGC 6791 rows.

  I did not re-read the originals. The critic (C1) is meant to.
- Errors are as published and mean different things from row to row: fit-only (VandenBerg+2013 +-0.25, Dotter+2010),
  stat +- sys (Gontcharov), 95 % intervals (Hansen+2013), ranges (Brogaard+2017, Kaluzny+2014), or none (visual
  fits). The medians and ranges in section 6 are unweighted.
- Distances and reddenings are in mixed kinds and are **not converted** to our mu606/E68 scale; L0/S1 handle
  conversions. Some cells are adopted rather than fitted values ("adopt.").
- [Fe/H] is on each paper's own scale (ZW/CG for MF09, De Angeli and Salaris & Weiss; [M/H] for some). Ours is the
  posterior mean.
- The MF09 Gyr scaling (x 12.8) is their D07 zero point, not an independent absolute age. De Angeli+2005 values are
  normalized only.
- Ying's published rows:
  - NGC 5053 comes from his fiducial-line file (F03);
  - 47 Tuc and M15 cannot be reproduced from his 2D-KS files (F24, F25);
  - M55 is set by his E floor (F06);
  - his NGC 6362 result has no code or result files on disk (F25 impact).
- Our M30, M55 and M15 (W) rows are box-corner / age-ceiling fits (F01, F06). They are lower bounds of W's preference,
  not ages.
- MC physics:
  - our DSEP4 rows are the Monte Carlo-on reruns, labelled as in age_table.py;
  - the NGC 6791 "OG isochrones" rows and Dufresne+2026 used isochrones with MC physics off, per the audit (L9);
  - the DSEP3 dsepX_fixed row is physics on.

  I did not re-check run logs (out of scope; read-only).
- No Slurm jobs were run. Only files inside lit_boxes/ were written: S2_scripts/, S2_our_fits.json, S2_rows.json,
  lit_ages.csv/.md/.json, lit_ages_table.py and the PNGs, and dl/ying2025/ for the arXiv page and the ApJ PDF.

## 9. Files and commands

- Scripts in `S2_scripts/`:
  - `our_fits.py`: our fit values;
  - `cells.py` and `build_rows.py`: rows, `lit_ages.csv`, `S2_rows.json`;
  - `lit_stats.py`: section 6;
  - `md_table.py`: section 5;
  - `make_json.py`: `lit_ages.json`.

  Also `lit_ages_table.py`, which makes the PNGs. All were run with
  `/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python` on the login node, each in seconds.
- `lit_ages.json`: 217 rows (after F1) (the CSV fields, with numbers and booleans typed), 6 PNG paths, and 90 bibliography
  entries keyed as `short_ref`. It parsed back as valid JSON.
- No git commit or push_code.sh. CONTEXT says the driver backs up the code at the end.

END OF REPORT
