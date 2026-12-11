# L8: 47 Tuc (NGC 104) literature review: distance, reddening, ages, composition

Agent L8_47Tuc, started 2026-12-10. Conventions: mu606 = apparent F606W modulus (grid `distance_modulus`), E68 = E(F606W-F814W)
(grid `extinction_ebv`). Coefficients from `L0_conversions.json` (stated where used). "orig" = read in the original
(LaTeX/PDF/VizieR/table file); "abs" = abstract only; "sec" = secondary compilation; "unverified" = not checked.
Downloads: `dl/47tuc/<source>/`. Scripts: `L8_scripts/`.

## 0. Local sources re-read (originals on disk)

### Harris 1996 (2010 edition), `audit/A3_distance_reddening_data/harris2010/mwgc.dat` (read in original)
- l.73: NGC 104 = 47 Tuc, RA 00 24 05.67, Dec -72 04 52.6 (J2000); l = 305.89, b = -44.89; **R_sun = 4.5 kpc**, R_gc 7.4 kpc.
- l.253: **[Fe/H] = -0.72 (wt 10), E(B-V) = 0.04, V_HB = 14.06, (m-M)_V = 13.37**, V_t 3.95, M_V,t -9.42.
  Implied mu0 = 13.37 - 3.1 x 0.04 = 13.25.
- l.434: c = 2.07, r_c = 0.36', r_h = 3.17'.

### Ying et al. 2025 (ApJ 987, 52; arXiv:2505.02969), LaTeX `audit/A3_distance_reddening_data/arxiv_src/x/main.tex` (read in original)
- Table 4 (l.200-208), NGC 104 priors: **[Fe/H] N(-0.77, 0.05)** (Cordero et al. 2014; Koch & McWilliam 2008; Wang et al. 2017),
  **[alpha/Fe] N(0.31, 0.05)** (Cordero 2014; Koch & McWilliam 2008); **mu Uniform 13.15-13.45** (Denissenkov et al. 2017;
  Brogaard et al. 2017); **"E(V-I)" Uniform 0.0-0.05** (Denissenkov et al. 2017). (The dagger note, l.219, adds Harris 2010,
  Carretta 2009, SF11, VandenBerg & Denissenkov 2018, BV21 for all GCs.)
- Table 2 DEBs (l.129-132), from Thompson et al. 2020: E32p 0.8617(47) Msun, L 1.65(5), R 1.1834(34); E32s 0.8268(45), 1.14(4),
  1.0045(40); V69p 0.8762(48), 1.96(6), 1.3148(51); V69s 0.8588(60), 1.56(5), 1.1616(62).
- Binary fraction (l.284): 47 Tuc -0.84 / 0.009 (Milone et al. 2012); PDMF Ebrahimi et al. 2020.
- Table 6 (l.381-394): two-population fiducial fits (chi^2): P1 11.91 +- 0.86 Gyr, mu 13.39 +- 0.04, E 0.01 +- 0.01, [Fe/H] -0.78;
  P2 12.02 +- 0.87, 13.36 +- 0.05, 0.02 +- 0.01, [Fe/H] -0.79.
- **Table 7 (l.496-503), NGC 104 rows** (all flagged in_ying2025_table7 below; same numbers in `A1_dl_ying2025/ying2025_raw.txt` l.1297-1320):
  - Ying 2025 Voronoi binning: **11.89 +- 0.84 Gyr**, [Fe/H] -0.78 +- 0.04, mu **13.37 +- 0.05**, E **0.02 +- 0.01**.
  - Ying 2025 2D KS: **11.76 +- 0.76 Gyr**, [Fe/H] -0.77 +- 0.03, mu **13.40 +- 0.05**, E **0.02 +- 0.01**.
  - Ying 2025 DEBs: **11.36 +- 0.81 Gyr**, [Fe/H] -0.77 +- 0.05, no distance/reddening.
  - Brogaard et al. 2017: **"10.4 ~ 13.4"** Gyr.
  - Simunovic et al. 2023: **12.42 +- 0.05 +- 0.08** Gyr.
- Ying's mu, E are our mu606, E68 (CONTEXT). T7 2D KS: mu0 = 13.40 - 2.68 x 0.02 = 13.35 (L0 R) or 13.34 (audit R 2.815).

### Baumgardt & Vasiliev 2021 (MNRAS 505, 5957; arXiv:2105.09526), LaTeX `audit/A3_distance_reddening_data/bv21/x/` (read in original)
`findis_tab.tex` l.34, NGC 104 row (kpc; my conversion to mu0):

| column | value (kpc) | as mu0 | isochrone-independent? |
|---|---|---|---|
| GEDR3 parallax dist. (median 1/plx after BV21's -0.007 mas shift) | 4.367 +0.189/-0.174 | 13.201 +0.092/-0.088 | yes (geometric) |
| GEDR3 kinematic dist. (N-body fit to Gaia PM dispersion vs LOS dispersion) | 4.533 +- 0.067 | 13.282 +- 0.032 | yes (dynamical; N-body model dependence) |
| HST kinematic dist. (Watkins et al. 2015a PMs; their table `tab:hstkin` l.198: lit 4.45 +- 0.50, BV21 4.545 +- 0.047) | 4.522 +- 0.085 | 13.277 +- 0.041 | yes (dynamical) |
| Subdwarf dist. (BV21's own Gaia EDR3 subdwarfs + ACS ridge line; uses isochrones only for the colour-metallicity correction) | 4.406 +0.165/-0.159 | 13.220 +- 0.080 | semi-empirical (reddening-dependent) |
| Star count dist. (shifted to the common scale) | 4.779 +- 0.197 | 13.397 +- 0.090 | yes, but rescaled |
| Lit. dist. (mean of 27 literature moduli, below) | 4.512 +0.040/-0.039 | 13.272 +- 0.019 | **no** (majority CMD fits) |
| **Mean distance** | **4.521 +- 0.031** | **13.276 +- 0.015** | mixed |
| N_Tot | 33 | | |

- Parallax: VB21's final VizieR table (J/MNRAS/505/5978/tablea1, `dl/ngc4147/vb21_vizier/vb21_cfa.tsv` l.50, read in original) gives
  NGC 104 **plx = 0.232 +- 0.009 mas** (L21 zero point applied per star; error incl. systematic), pmRA 5.252 +- 0.021, pmDE
  -2.551 +- 0.021, N = 39932. 1/0.232 = 4.31 kpc (mu0 13.17 +- 0.08); with BV21's -0.007 mas shift (paper.tex l.147-151: "L21
  might have been overcorrecting ... by ~0.007 mas"; i.e. plx 0.225) -> 4.44 kpc, mu0 13.24 +- 0.09. BV21's 4.367 kpc implies
  0.229 mas, i.e. BV21 used an earlier VB21 version with plx ~0.236 (same pattern found by L4 for M30; inference).
  Statistical error is tiny; the 0.009 mas is dominated by the ~0.01 mas spatially-correlated Gaia systematic, so the parallax
  gives mu0 to only +- 0.09 mag even for 47 Tuc.
- `distab.tex` l.97-123: the 27 literature moduli BV21 averaged for NGC 104 (method labels are BV21's; my classification):

| # | source | BV21 label | mu0 | isochrone-independent? |
|---|---|---|---|---|
| 1 | Ferraro et al. 1999 | ZAHB | 13.31 +- 0.07 | no (ZAHB models) |
| 2 | Zoccali et al. 2001 | WD cooling | 13.27 +- 0.14 | semi-empirical (WD sequence fit to local DA WDs with parallaxes) |
| 3 | Feast, Whitelock & Menzies 2002 | Mira | 13.38 +- 0.12 | empirical (Mira PL, LMC/parallax ZP) |
| 4 | Grundahl et al. 2002 | CMD fitting | 13.33 +- 0.11 | no/semi (Stromgren MS fit to subdwarfs) |
| 5 | Gratton et al. 2003 | CMD fitting | 13.38 +- 0.08 | semi-empirical (Hipparcos subdwarf MS fit) |
| 6 | Weldrake et al. 2004 | RR Lyrae | 13.14 +- 0.25 | empirical (one RR Lyrae, M_V-[Fe/H]) |
| 7 | Recio-Blanco et al. 2005 | CMD fitting | 13.28 +- 0.08 (BV21 shift -0.10 applied in averaging) | no |
| 8 | Salaris et al. 2007 | CMD fitting | 13.18 +- 0.05 | semi (WD cooling-sequence fit / MS fit, check) |
| 9 | Bergbusch & Stetson 2009 | CMD fitting | 13.25 | no |
| 10 | Dotter et al. 2010 | CMD fitting | 13.26 | no |
| 11 | Paust et al. 2010 | CMD fitting | 13.25 | no |
| 12 | McDonald et al. 2011 | SED | 13.32 +- 0.09 | no (model SEDs + isochrone L-T) |
| 13 | Cohen & Sarajedini 2012 | Subdwarfs | 13.27 | semi-empirical (Hipparcos subdwarfs) |
| 14 | Woodley et al. 2012 | WD cooling | 13.36 +- 0.06 | semi (WD models/ fit to SMC?) check |
| 15 | Piotto et al. 2012 | CMD fitting | 13.25 | no |
| 16 | VandenBerg et al. 2013 | CMD fitting | 13.25 | no (ZAHB) |
| 17 | Richer et al. 2013 | WD cooling | 13.30 +- 0.08 | no (WD models) |
| 18 | Chen et al. 2014 | CMD fitting | 13.20 | no |
| 19 | Correnti et al. 2016 | CMD fitting | 13.31 +- 0.05 | no (Bayesian isochrone fit) |
| 20 | Brogaard et al. 2017 | Eclipsing binary | 13.21 +- 0.06 | yes (EB surface-brightness / bolometric) |
| 21 | Denissenkov et al. 2017 | CMD fitting | 13.19 +- 0.05 | no (MESA ZAHB / CMD) |
| 22 | O'Malley et al. 2017 | CMD fitting (MS fitting to HST/Gaia subdwarfs) | 13.44 +- 0.20 | semi-empirical |
| 23 | Wagner-Kaiser et al. 2017 | CMD fitting | 13.28 +- 0.01 | no |
| 24 | Chen et al. 2018 | Parallax (Gaia DR2) | 4.45 +- 0.12 kpc = 13.24 +- 0.06 | yes (geometric) |
| 25 | Fu et al. 2018 | CMD fitting | 13.22 | no |
| 26 | Thompson et al. 2020 | Eclipsing binary | 4.54 +- 0.03 kpc = 13.285 +- 0.014 | yes (EB) |
| 27 | Valcin et al. 2020 | CMD fitting | 13.26 +- 0.03 | no |

So BV21's 47 Tuc mean combines: Gaia EDR3 parallax (in the likelihood), Gaia and HST kinematic distances, their own subdwarf fit,
the rescaled star-count distance, and the 27-entry literature mean, of which ~15 are isochrone/ZAHB/CMD fits.
Unlike the metal-poor clusters, 47 Tuc **does** have a Gaia parallax term and two kinematic terms (isochrone-independent).
BV21's combination (l.380-430): straight averaging per method, CMD/RRL get +0.023 sys added, EB/IR-RRL +0.038, subdwarf 0.077;
minimum error 0.07 except EB/IR RRL; error inflated by sqrt(chi2_r). The quoted +-0.015 is a formal error.

## 1. Eclipsing binaries (arXiv LaTeX in `dl/47tuc/<source>/x/`, read in original)

### Thompson et al. 2010, AJ 139, 329 (CASE IV, V69; arXiv:0910.4262), `thompson2010/x/ms.tex`
- Abstract (l.62) and l.889: **(m-M)_V = 13.35 +- 0.08** to V69, assuming E(B-V) = 0.04 (l.415: Harris, Gratton 2003, Percival 2002).
  mu0 = 13.35 - 3.1 x 0.04 = 13.23 (my conversion; BV21 did not list it, they list Thompson 2020 instead).
- Age (abstract): **11.25 +- 0.21 (random) +- 0.85 (systematic) Gyr**, Dartmouth isochrones, [Fe/H] -0.70, [alpha/Fe] +0.4, Y 0.255.

### Thompson et al. 2020, MNRAS 492, 4254 (CASE VIII, E32 + V69; arXiv:2001.01481), `thompson2020/x/47Tuc_Thompson_etal_final.tex`
- Reddening adopted (l.650-656): nominal **E(B-V)_nom = 0.03 +- 0.01**, following Brogaard 2017; A_V = 0.086 (l.773, A_V/E = 3.1 x actual E(B-V) 0.028).
- Distances from L + BC_V (Casagrande & VandenBerg 2014 BCs), l.773-776: **mu0 = 13.283(33), 13.306(26), 13.277(24), 13.287(22)** for E32p,
  E32s, V69p, V69s; 4.54(7), 4.58(6), 4.52(5), 4.54(5) kpc; **mean 4.55 +- 0.03 kpc** (abstract). My mean of the 4 moduli: 13.288;
  4.55 kpc = mu0 13.290 +- 0.014.
- Colour-surface-brightness (Pietrzynski 2019 calibration), l.789-791: 4.55(15), 4.57(15), 4.44(15), 4.45(15); **mean 4.50 +- 0.07 kpc
  = mu0 13.27 +- 0.03**.
- Sensitivities (Table tab:distsen, l.835-848): +50 K in Teff -> +0.076 kpc (+0.036 mag) in D1; +0.01 in E(B-V)_nom -> +0.003-0.007 kpc
  (D1, i.e. nearly reddening-free), +0.018 kpc in D2. So the EB L-based distance carries a **Teff-scale systematic ~0.035 mag per 50 K**
  (Brogaard's Teff error 72 K -> ~0.05 mag), which the quoted +-0.03 kpc omits. Both EB methods are isochrone-independent.
- l.825-830: making V69's IR distances concordant moves all eight ~0.1 kpc beyond Chen et al. 2018 (Gaia DR2 4.45 kpc).
- Fig. caption (l.964): CMD comparisons use "true distance modulus (13.224)" and E(B-V) 0.03 -- not the 13.29 of their Sect. 5.1
  (inconsistency in the paper; noted).
- Age (abstract; Sect. 5.2 l.901-905): **12.0 +- 0.5 Gyr** (Dartmouth isochrones, M-R diagram of E32+V69 + V/(B-V) CMD), Y ~0.25,
  [Fe/H] -0.75..-0.70, [alpha/Fe] +0.4; bracket "older than 11.5 +- 0.5 ([Fe/H] -0.75), younger than 12.0 +- 0.5 ([Fe/H] -0.70)".
- BV21 used this as "4.54 +- 0.03 kpc" (Eclipsing Binary).

### Brogaard et al. 2017, MNRAS 468, 645 (arXiv:1702.03421), `brogaard2017/x/mnras_brogaard_47tuc.tex`
- Abstract: nominal **E(B-V) = 0.03 +- 0.01**; V69 Teff 5900 +- 72 K; **(m-M)_0 = 13.21 +- 0.06 (random) +- 0.03 (systematic)**; age
  **11.8 Gyr best, firm 3-sigma limits 10.4 and 13.4 Gyr** (this is the "10.4 ~ 13.4" in Ying T7).
- Table 1 (`table:data`, l.240-275), V69 system ("system" column = 3rd value is per component; first = system):
  - at E(B-V)_nom = 0.030: **(m-M)_V = 13.30(6)**, **(m-M)_F606W = 13.26(6)** [system], (V-M_V)_0 = 13.20(6), (m606-M606)_0 = 13.17(6), 4365 +- 120 pc.
  - at E(B-V)_nom = 0.040: (m-M)_V 13.34(6), (m-M)_F606W 13.30(6), true 13.21 / 13.18(6), 4405 +- 120 pc.
  - Footnote 4: CV14 Table A1 at Teff 5900, [Fe/H] -0.76: R_606 = 2.870, R_814 = 1.882 per nominal E(B-V); E(606-814) = 0.987 x E_nom.
- **Photometric zero point** (l.598-612): their F606W for V69 (outer field) vs Sarajedini et al. 2007 (ACS GCS central field): ~0.04 mag
  difference "such that F606W magnitudes seem fainter in the central field"; with the Sarajedini zero point the F606W true modulus
  would be 0.01-0.02 mag *larger* than from V. Our data are on the ACS GCS (Sarajedini 2007) system, so the EB apparent F606W
  modulus on our scale is ~13.26 + 0.04 = **~13.30** at E_nom 0.03 (inference from their text).
- Adopted (l.617-621): (m-M)_0 = 13.21 +- 0.06 +- 0.03 (V-band result, E(B-V) 0.03; the 0.03 systematic from the V vs F606W spread
  and an NGC 6362 V40 check).
- Na D reddening (l.485-490): EWs of interstellar Na I D in 5 giant spectra (Thygesen 2014), Munari & Zwitter 1997 calibration:
  **E(B-V) = 0.020 +- 0.002** (error of mean; extrapolated below the calibration range, so "much more uncertain").
- Reddening review (l.451-483): Harris 0.04 traces to Hesser et al. 1987 (0.04 +- 0.01), while Hesser 1976 recommended 0.03;
  SFD98 0.032; Schlafly et al. 2011 0.028; nominal vs turnoff E(B-V) differ by 0.002 (CV14).
- Ages: best 11.8 Gyr ([Fe/H] -0.7, [alpha/Fe] +0.4, [O/Fe] +0.6, Y 0.250, Victoria-Regina models, VandenBerg 2014 type; l.1232);
  12.5 Gyr if no O enhancement / 12.75-13.0 if Y primordial (l.1236); M-L alone 11.75 +- 0.5 (1 sigma; l.819).
  WD comparison (l.1110-1118): Campos et al. 2016 WD extrapolated to (m-M)_V 13.30 gives 11.43 +0.4/-0.2 Gyr.
- Quoted literature (l.163-172): Woodley 2012 WD (m-M)_0 13.36 +- 0.08; Watkins 2015 dynamical 13.09 +- 0.04 (4150 +- 80 pc);
  Hansen 2013 WD 13.32 +- 0.09 with age 9.9 +- 0.7 (95 %), their V69 reanalysis 10.39 +- 0.54; Garcia-Berro 2014 ~12 Gyr at mu0 13.20.

## 2. Gaia parallaxes (originals read)

47 Tuc sits in front of the SMC, so its parallax zero point can be measured locally against the SMC background (the only GC where
the ~0.01 mas angular-covariance floor can be beaten). This gives the most precise geometric distance of any GC.

| source | parallax (mas) | ZP treatment | mu0 (my conv.) | where / verified |
|---|---|---|---|---|
| Chen, Kalirai et al. 2018, ApJ 867, 132 (arXiv:1807.07089), Gaia DR2 | pairwise 0.2247 +- 0.0006 +- 0.0060 (weighted mean 0.2262, squares 0.2267) | local SMC background + quasars behind SMC (pi_SMC = 0.0192 +- 0.0060) | **4.45 +- 0.01 +- 0.12 kpc = 13.242 +- 0.06** | Table tab:47summary l.383-388, abstract; `chen2018/x/sample62.tex`, orig |
| Maiz Apellaniz, Pantaleoni Gonzalez & Barba 2021, A&A 649, A13 (arXiv:2101.10206), Gaia EDR3 | 0.2278 +- 0.0097 (L21 + their own ZP + angular covariance; Table "results" l.755; d = 4.42 +0.20/-0.18) -> **SMC-corrected 0.2209 +- 0.0017 (stat), +- 0.003 realistic** | uncorrected bias 6.9 +- 1.6 uas measured from SMC stars behind 47 Tuc (SMC at 62.8 kpc, Cioni 2000) | **4.53 +- 0.06 kpc = 13.28 +- 0.03** | l.826-841, `maiz2021/x/ms.tex`, orig. They note SMC stars are fainter -> possible magnitude-dependent bias (included in the 3 uas) |
| Vasiliev & Baumgardt 2021 (VizieR J/MNRAS/505/5978/tablea1), EDR3 | 0.232 +- 0.009 (incl. sys) | L21 per star | 13.17 +- 0.08; with BV21's -0.007 mas: 13.24 +- 0.09 | sec. 0; orig |
| BV21 table column | (implies 0.229) | L21 + 0.007 shift | 4.367 +0.189/-0.174 kpc = 13.20 +- 0.09 | sec. 0; orig |
| Cruz Reyes, Anderson et al. 2024, A&A 684, A173, DR3 | **0.226 +- 0.010** (N = 53656 members; E(B-V) 0.04 listed) | L21 + angular covariance | 13.23 +- 0.10 | `dl/ngc4147/cruzreyes2024/x/RR.tex` l.673 (cluster table), orig |
| Lengen, Anderson, Cruz Reyes et al. 2026, A&A 706, A87 (arXiv:2509.16331), tablee2 row 1 | plx_gaia 0.22564 +- 0.00953 (Cruz Reyes); **plx_fit 0.22997 +- 0.00685** | joint RRL/T2Cep Leavitt-law + GC parallax fit (Gaia Wesenheit, reddening-free); 47 Tuc fitted with 1 RRab (V9) | **mu_fit = 13.1916 +- 0.0647**; their muBV21 13.2757 +- 0.0144 | `dl/ngc4147/lengen2026_vizier/tablee2.tsv` l.51, orig (VizieR) |

Notes:
- The SMC-referenced values (Chen 2018: 13.24 +- 0.06; Maiz Apellaniz 2021: 13.28 +- 0.03) are the best geometric distances. The
  global-L21 values (0.226-0.232 mas) give 13.17-13.24 with +-0.09 dominated by the ~0.01 mas correlated systematic.
- Lengen 2026's 13.19 +- 0.06 is largely this cluster's own parallax pulled by one RR Lyrae through their global PL zero point; not
  independent of the Gaia value. Lengen's global fit runs ~0.1-0.27 mag short of BV21 for other clusters (L7 M15 note).

## 3. Kinematic, white-dwarf, TRGB, RR Lyrae and other distances (originals read unless marked)

### Kinematic (isochrone- and reddening-independent; N-body / Jeans model dependence)
| source | value | mu0 | where / verified |
|---|---|---|---|
| Watkins, van der Marel, Bellini & Anderson 2015, ApJ 812, 149 (HSTPROMO III; arXiv:1509.00513) | **4.15 +- 0.08 kpc** (HST PMs vs Gebhardt 1995 LOS; Jeans) | 13.09 +- 0.04 | Table l.536, text l.616 (McLaughlin 2006 4.0 +- 0.35); `watkins2015/x/paper.tex`, orig |
| Baumgardt, Hilker, Sollima & Bellini 2019, MNRAS 482, 5138 (arXiv:1811.01507) | **D_kin = 4.45 +- 0.04 kpc** (N-body fit to Gaia DR2 + HST PM and LOS dispersions) | 13.242 +- 0.020 | `baumgardt2019/x/distances_tab.tex` l.11, orig |
| BV21 Gaia EDR3 kinematic | 4.533 +- 0.067 kpc | 13.282 +- 0.032 | sec. 0, orig |
| BV21 HST kinematic (Watkins 2015 PMs re-fitted with N-body) | 4.545 +- 0.047 kpc | 13.288 +- 0.022 | BV21 tab:hstkin, orig |
| McLaughlin et al. 2006, ApJS 166, 249 | 4.0 +- 0.35 kpc | 13.02 +- 0.19 | via Watkins l.616 / Woodley T1 (sec) |
| Heyl et al. 2017 (as quoted by Chen 2018 l.431) | 4.29 +- 0.47 kpc | 13.16 +- 0.24 | sec only |

Kinematic distances for 47 Tuc spread 13.09-13.29 with the same HST PMs depending on the dynamical model (Jeans vs N-body),
so their systematic is ~0.1 mag; BV21's N-body values (13.28-13.29) are the most recent.

### White-dwarf distances (isochrone-independent but WD-model/mass dependent; all assume E(B-V) = 0.04)
| source | value | where / verified |
|---|---|---|
| Zoccali et al. 2001, ApJ 553, 733 (astro-ph/0101485) | **(m-M)_V = 13.27 +- 0.14** (WD sequence vs local parallax WDs) -> mu0 13.15 +- 0.14 (E 0.04; Woodley T1). Note: BV21 lists 13.27 as if it were mu0 | abstract, `zoccali2001/x/ms.tex`, orig |
| Woodley et al. 2012, AJ 143, 50 (arXiv:1112.1425) | **mu0 = 13.36 +- 0.02 +- 0.06** (4.70 +- 0.04 +- 0.13 kpc), WD SED fits to DA models, M_WD = 0.53 assumed | abstract, `woodley2012/x/ms_astroph_submit2.tex`, orig |
| Hansen et al. 2013, Nature 500, 51 (arXiv:1308.0032) | **mu0 = 13.32 +- 0.08 (+- 0.09 with M_WD 0.53 +- 0.03)** at E(B-V) 0.04 +- 0.02 (SI l.229-232); Fig. 2 caption mu_606W = 13.38 | `hansen2013/x/nat_astroph_SI.tex`, orig |
| Brogaard 2017 (l.1120-1126): with mu0 13.21 Woodley's eq. 8 implies M_WD = 0.583 instead of 0.53 | i.e. WD distances shift ~0.1-0.15 mag with the assumed WD mass | orig |

### TRGB, RR Lyrae, Mira, other
| source | value | calibration / notes | where / verified |
|---|---|---|---|
| Bono et al. 2008, ApJ 686, L87 (arXiv:0809.0863), TRGB | m_I(TRGB) = 9.46 +- 0.06, m_I0 = 9.39 +- 0.08 (E(B-V) 0.04 +- 0.02); **mu0 = 13.32 +- 0.09** | Lee et al. 1993 TRGB scale (tied to RR Lyrae M_V-[Fe/H]) | l.308-318, 387-390, `bono2008/x/ms.tex`, orig |
| Bono et al. 2008, RR Lyrae V9 K band | <K0> = 12.66 +- 0.02; **mu0 = 13.47 +- 0.11** | Sollima et al. 2008 empirical K-band PL; V9 (only RRL, "suspected to be slightly evolved", Storm 1994) | l.355-360, 398-402, orig |
| Weldrake et al. 2004 (BV21 list) | RR Lyrae 13.14 +- 0.25 | V9 | BV21 distab l.112 (sec) |
| Storm et al. 1994 | Baade-Wesselink of V9: 13.23 +- 0.17 | | Woodley T1 l.99 (sec) |
| Feast, Whitelock & Menzies 2002 | Mira PL: 13.38 +- 0.12 | LMC-based Mira PL | BV21 distab l.99 (sec) |
| Kaluzny et al. 2007 | EB (blue-straggler/other system): 13.28 +- 0.07 | | Woodley T1 l.87 (sec) |
| Freedman et al. 2020, ApJ 891, 57 (arXiv:2002.01550) | uses 47 Tuc's DEB distance as the **anchor** (Thompson: "4.41 +- 0.06 and 4.60 +- 0.09 kpc ... mu0 = 13.27 +- 0.07"; l.526) of its GC TRGB calibration (M_I = -4.05 +- 0.05 +- 0.08, l.624) | circular for 47 Tuc; no independent TRGB distance | `freedman2020/x/TRGB-REDDENINGS.tex`, orig |
| Lengen et al. 2026 (sec. 2) | 13.19 +- 0.06 (1 RRL + own parallax) | | orig |

Note: the "4.41 and 4.60 kpc" in Freedman 2020 (citing a 2019 preprint of Thompson et al.) differ from the published Thompson 2020
per-system values; the published paper gives 4.55 +- 0.03 (L) and 4.50 +- 0.07 (SB). The isolated V9 RR Lyrae and old TRGB
calibrations are weak (single star / metal-rich tip outside modern calibrations).

## 4. Subdwarf / ZAHB / HB-model / isochrone distances and the ages that come with them (originals read)

### 4a. Spectroscopic-reddening + subdwarf MS fitting (semi-empirical: Hipparcos subdwarfs; isochrones only for colour corrections)
- **Gratton et al. 2003, A&A 408, 529 (astro-ph/0307016)**, `dl/47tuc/gratton2003/x/h4497.tex`: reddening from H-alpha Teff vs B-V and
  b-y of TO/SGB stars vs field subdwarfs: **E(B-V) = 0.024 +- 0.004** (l.543-545; systematic from field/cluster Teff offsets
  discussed after). Table 3 (l.725-741): [Fe/H] = **-0.66 +- 0.04**, [alpha/Fe] = **0.30 +- 0.02**, (m-M)_V(B-V) 13.47 +- 0.03,
  (m-M)_V(b-y) 13.57 +- 0.03, **<(m-M)_V> = 13.52 +- 0.08, binary-corrected 13.50 +- 0.08** -> mu0 = 13.43 (my conv., E 0.024);
  BV21 lists 13.38 +- 0.08, Woodley T1 13.40 (deredden with 0.04). Ages: **11.2 +- 1.1 Gyr** (no diffusion), 10.8 +- 1.1 (diffusion)
  (Straniero et al. 1997 isochrones, Y corrected; l.1116).
- **O'Malley, Gilligan & Chaboyer 2017, ApJ 838, 162 (arXiv:1703.01915)**, `dl/ngc4147/omalley2017/x/ClustersArxiv.tex`: MS fitting of
  DSEP isochrones calibrated on HST/Hipparcos-parallax subdwarfs; input E(B-V) 0.03, [Fe/H] -0.76 (l.267). Table "Results" (pi_10
  weighted, l.314): ISO-P (m-M)_V 13.57 +- 0.20, age 11.5 +- 2.0; ISO-VC 13.56 +- 0.20, 11.6 +- 2.1; **combined (m-M)_V 13.56 +- 0.20,
  age 11.6 +- 2.0 Gyr**. pi_12 weighted (l.355): combined 13.54 +- 0.20, 11.6 +- 2.0. mu0 = 13.56 - 0.093 = 13.47 (BV21: 13.44 +- 0.20).
- BV21's own Gaia-EDR3 subdwarf fit: 13.22 +- 0.08 (sec. 0). (Cohen & Sarajedini 2012: 13.27, Percival et al. 2002: 13.25 +0.06/-0.07,
  Carretta et al. 2000: 13.45 +- 0.09, Reid 1998: 13.57 +- 0.15, Grundahl 2002 13.21 +- 0.04 +- 0.07 -- via Woodley T1 / BV21, sec.)
- Subdwarf distances for 47 Tuc scatter 13.22-13.47: the metal-rich subdwarf sample is small and the result depends on the
  reddening (E 0.024 vs 0.04 is 0.1 mag in V and more via colour) -- not adopted for the prior.

### 4b. HB-model / ZAHB distances (model-dependent: cross-check only)
- **Denissenkov, VandenBerg, Kopacki & Ferguson 2017, ApJ 849, 159 (arXiv:1706.05454)** = Ying's "D17" box source,
  `dl/47tuc/denissenkov2017/x/ms.tex`: MESA HB population synthesis, [Fe/H] -0.70, [alpha/Fe] +0.4, Y0 0.257/0.270/0.287 (abstract);
  **(m-M)_V = 13.27, E(B-V) = 0.026** fitted in (F606W-F814W)_0 (l.889; "could be in error by as much as ~0.02"); E(B-V) becomes
  0.039 in (V-I)_0 and 0.058 in (B-V)_0 (l.1886-1888); first iteration gave E 0.015, (m-M)_V 13.28 (l.875); (m-M)_V ~13.33 if RGB mass
  loss 0.13 instead of 0.20 Msun (l.1925). (m-M)_F606W = (m-M)_V - 0.246 E(B-V) = **13.264** (l.1034, CV14). mu0 = 13.27 - 3.1 x 0.026
  = 13.19 (BV21: 13.19 +- 0.05). Age **13.0 Gyr** (VR isochrones, Y 0.271, TO colour shifted by -0.016; l.1050-1070); "reduced by
  ~0.6 Gyr if O higher by 0.2 dex" (l.1900). No error bar quoted on the modulus (KS-sensitive to ~0.02 mag "for the assumed abundances").
- **VandenBerg, Brogaard, Leaman & Casagrande 2013, ApJ 775, 134 (arXiv:1308.2257)**, `dl/ngc4147/vdb2013/x/ms.tex`: for 47 Tuc they
  **adopt the V69 EB distance re-derived with E(B-V) = 0.032 (SFD98): (m-M)_V = 13.35 = (m-M)_F606W 13.34** (l.1138-1157; A606 = 2.80
  E(B-V), Sirianni). Table 2 (l.4939): [Fe/H] -0.76, **age 11.75 +- 0.25 Gyr**, method V, range 11.50-11.75. (BV21 lists VdB13 13.25.)
- Ferraro et al. 1999 ZAHB 13.31 +- 0.07; Salaris et al. 2007 HB 13.18 +- 0.03 +- 0.04 (Woodley T1); VandenBerg et al. 2024 ZAHB:
  not checked here.

### 4c. Isochrone / CMD fits on the ACS Treasury photometry (model-dependent; distance shares the age degeneracy)
| source | distance as published | kind | reddening | on our scale (mu606, E68) | where |
|---|---|---|---|---|---|
| Dotter et al. 2010, ApJ 708, 698 (arXiv:0911.2469) | **DM_F814W = 13.30, E(6-8) = 0.023**, [Fe/H] -0.70, [a/Fe] 0.2 | apparent F814W | E(F606W-F814W) fitted | **mu606 = 13.323, E68 = 0.023** | Table "age" l.1193, `dl/ngc4147/dotter2010/x/PaperIX_ph.tex`, orig |
| Wagner-Kaiser et al. 2017, MNRAS 468, 1038 (arXiv:1702.08856) | **(m-M)_V = 13.378 +- 0.004, A_V = 0.105 +- 0.002**, Y 0.271 +- 0.003, [Fe/H] -0.72 fixed | apparent V | A_V fitted (E(B-V) 0.034) | mu0 13.273; mu606 ~13.37, E68 ~0.036 | resTable l.374 (active row), `wk2017b/x/ACS_GCs.tex`, orig; prior row l.245: 13.37 +- 0.05, A_V 0.124 +- 0.041 |
| Valcin et al. 2020, JCAP 12, 002 (arXiv:2007.06594) | **D = 4.48 +0.08/-0.11 kpc, A_V = 0.06 +- 0.03**, [Fe/H] -0.81 | distance | A_V fitted | mu0 13.257 | appendix l.807, `valcin2020/x/GC_ages_Bayesian_v2.tex`, orig |
| Valcin et al. 2025 (arXiv:2503.19481) | **D = 4.494 +- 0.027 kpc, E(B-V) = 0.010 +- 0.006, R_V 2.85 +- 0.92**, [Fe/H] -0.799 +- 0.037, [a/Fe] 0.414 +- 0.033, Y 0.279 +- 0.014 | distance (BV21 Gaussian prior) | fitted | mu0 13.263 | l.1255, `valcin2025/x/main.tex`, orig |
| Ying et al. 2025 T7 | mu 13.37 +- 0.05 / 13.40 +- 0.05, E 0.02 +- 0.01 | our mu606, E68 | fitted in box | mu0 13.32-13.35 | sec. 0 |

### 4d. Relative-age papers (47 Tuc rows; originals read)
- **Marin-Franch et al. 2009, ApJ 694, 1498 (arXiv:0812.4541)**, `dl/ngc4147/marinfranch2009/x/ms.tex` Table GCages l.1605: [M/H]_ZW -0.57,
  [M/H]_CG -0.64, M_F606W^TO 4.13 +- 0.07; **normalized ages 0.96 +- 0.07 (D07_ZW), 1.02 +- 0.07 (D07_CG)**, 1.07 +- 0.08 (P04_CG),
  1.02 +- 0.07 (B94_CG), 1.05 +- 0.09 (G00_CG); group "old". Absolute scale: low-Z mean 12.80 +- 0.17 Gyr (D07; l.705-708) ->
  **12.29 +- 0.92 (ZW), 13.06 +- 0.92 (CG)** (my conversion; error = 0.07 x 12.8 (+) 0.17). MF09 calibrate MSTO with Gratton 2003
  moduli incl. 47 Tuc (m-M)_V 13.50 (l.446-449).
- **Forbes & Bridges 2010, MNRAS 404, 1203 (arXiv:1001.4289)**, `dl/ngc4147/forbes2010/x/gc.tex` l.772: NGC 0104 **13.06 Gyr**,
  [Fe/H] -0.78, source 1 (= MF09 D07_CG x 12.8).

### 4e. Single-cluster Bayesian / isochrone fits (originals read)
- **Simunovic et al. 2023, ApJ 950, 135 (arXiv:2304.11240)**, `dl/47tuc/simunovic2023/x/NGC104_G4CS_v6_arxiv.tex`: BASE-9 on GeMS/GSAOI Ks +
  HST optical, DSED isochrones **solar-scaled [alpha/Fe] = 0, [M/H] fixed -0.5, Y fixed 0.28** (priors table l.478-490; (m-M)_V prior
  N(13.37, 0.1), A_V N(0.1, 0.05)). Table final_results (l.575-588): **age 12.42 +0.05/-0.05 +- 0.08 Gyr; A_V = 0.090 +- 0.002 +- 0.028;
  (m-M)_V = 13.340 +- 0.003 +- 0.004**; abstract mu0 = 13.250 +- 0.003 +- 0.028. (E(B-V) = 0.029.) Model-dependent; the tiny errors
  are statistical only (fixed composition).
  Their literature table (tab:age_dist_table, l.597-635; secondary for the entries not read here): Fu et al. 2018 mu0 13.22, 12.0 Gyr;
  Brogaard 2017 13.21 +- 0.07, 12.25-12.75 (CMD) / 11.8 +1.6/-1.4 (EB); O'Malley 2017 13.47 +- 0.2, 11.6 +- 2.0; Niederhofer et al.
  2018 13.30; Wagner-Kaiser 2017 13.273 +- 0.004, 13.49; Correnti 2016 13.31 +0.04/-0.05, 11.6 +- 0.7; Li et al. 2014 13.40 +- 0.1,
  12.25-12.75; VandenBerg et al. 2014 13.31, 12.00; Dotter 2010 13.26, 12.75 +- 0.5; D17 13.19, 13.0; VdB13 13.25, 11.75 +- 0.25 (CMD)
  and 11.0 +- 0.5 (EB); Thompson 2020 13.29 +- 0.01, 12.0 +- 0.5; Thompson 2010 13.23 +- 0.08, 11.25 +- 0.88; Garcia-Berro 2014 13.20,
  ~12.0; Hansen 2013 13.32 +- 0.09, 9.9 +- 0.7; Woodley 2012 13.36 +- 0.06; Heyl et al. 2017 13.18 +- 0.24 (dynamical); Watkins 2015
  13.09 +- 0.04; Shao & Li 2019 13.25 +- 0.24 (Gaia DR2); Chen 2018 13.24 +- 0.06; Gaia Collaboration (Helmi) 2018 13.239 +- 0.002.
- **Correnti, Gennaro, Kalirai, Brown & Calamida 2016, ApJ 823, 18 (arXiv:1603.05254)**, `dl/47tuc/correnti2016/x/ms.tex`: WFC3/IR
  F110W-F160W fiducial incl. MS kink, Victoria-Regina isochrones (l.335), priors (l.317): age 9-15, [Fe/H] -0.77 +- 0.20, mu0 13.24 +- 0.25,
  E(B-V) 0.00-0.20. Table "GC parameter estimates" (l.372): **age 11.6 +- 0.7 Gyr, [Fe/H] -0.69 +- 0.08 (printed "+-0.8"), mu0 13.31
  +0.04/-0.05, E(B-V) 0.04 +0.01/-0.02**. Quotes (l.440) VandenBerg et al. 2014 (ApJ 794, 72): age 12.0 Gyr, (m-M)_V = 13.40, [Fe/H] -0.76,
  E(B-V) 0.028.

## 5. Part B: reddening

### 5a. Dust maps
- **SFD98 / SF11 from the IRSA DUST service** (queried 2026-12-10 at RA 6.02363, Dec -72.08128; `dl/47tuc/irsa_center/center_r5.xml`,
  `sfd_cut.fits`, `extinction.tbl`; IRSA's TLS chain needed `--cacert /etc/pki/tls/certs/ca-bundle.crt`; stats with the L1 script
  `L1_scripts/sfd_field.py`, read-only reuse; read in original):
  - refPixel: **E(B-V)_SFD = 0.0324, SandF (SF11) = 0.0279**; IRSA circle stats: mean SFD 0.0320 +- 0.0004 (min 0.0311, max 0.0325),
    SF11 mean 0.0275 +- 0.0003.
  - ACS field (|dx|,|dy| <= 2.45' incl. half a 1.5' pixel): **SFD 0.0322 +- 0.0002 (0.0318-0.0325) -> SF11 0.0277**; r < 10': 0.0312 +- 0.0009;
    r < 30': 0.0314 +- 0.0015; r < 60': 0.0325 +- 0.0033 (max 0.054, toward the SMC side).
  - `extinction.tbl`: A_V(CTIO) 0.105 (SFD) / 0.087 (S&F); A_I 0.064 / 0.049; A_B 0.140 / 0.118.
  - 47 Tuc is at b = -44.9 and 4.5 kpc (z ~ -3.2 kpc), far beyond the dust layer, so the 2D total applies. SFD's 6.1' beam is larger
    than the ACS field; at this low column the SFD systematic (~16 % / ~0.005 mag, plus the zero point ~0.003) dominates.
- Planck 2014 / GNILC: not queried (no service reachable without extra software); not needed given the agreement below. Unverified.
- 3D maps: Bayestar19 does not cover Dec -72 (dec > -30 only). Lallement/Vergely 2022 and Edenhofer 2024 reach only 1.25-3 kpc; at
  b = -45 the dust layer is fully crossed within ~0.5 kpc, so they would just reproduce the 2D column (not queried).
- Harris 2010: **E(B-V) = 0.04** (sec. 0). Brogaard 2017 traces it to Hesser et al. 1987 (0.04 +- 0.01); Hesser 1976 recommended 0.03.

### 5b. Cluster-specific, isochrone-independent reddenings
| source | E(B-V) | scale / method | where / verified |
|---|---|---|---|
| Gratton et al. 2003 | **0.024 +- 0.004** | Johnson; H-alpha (reddening-free Teff) vs B-V and b-y of TO/SGB stars, differential to Hipparcos subdwarfs; TO-star E (TO vs SGB difference 0.006 +- 0.005) | l.530-545, orig |
| Brogaard et al. 2017 | **0.020 +- 0.002** (stat; "much more uncertain", extrapolated) | Na I D equivalent widths (5 giants, Munari & Zwitter 1997) | l.485-490, orig |
| Brogaard et al. 2017 adopted | **0.03 +- 0.01 nominal** (= 0.028 at the TO) | review of literature + SFD/SF11 | abstract, l.479, orig |
| Thompson et al. 2020 | 0.03 +- 0.01 nominal (follows Brogaard) | | l.650-652, orig |
| Schlafly et al. 2011 (as quoted by Brogaard, D17) | 0.028 / 0.0275 | SF11 | Brogaard l.472; D17 l.880, orig (and IRSA today 0.0279) |
| VandenBerg et al. 2013 | 0.032 (SFD) adopted | | l.1145, orig |
| Hesser et al. 1987 / Hesser 1976 | 0.04 +- 0.01 / 0.03 | photometric (via Brogaard) | sec. |
| Salaris et al. 2007 (as quoted by Bono 2008, Woodley 2012) | 0.04 +- 0.02 | | sec. |

### 5c. Model-dependent reddenings (isochrone / HB fits; cross-check only)
| source | value | scale | where |
|---|---|---|---|
| Denissenkov et al. 2017 | E(B-V) = 0.026 (HB fit in F606W-F814W; "error up to ~0.02"); 0.039 in V-I, 0.058 in B-V; first iteration 0.015 | nominal E(B-V) via CV14 | l.875-890, 1886-1888, orig |
| Dotter et al. 2010 | **E(6-8) = 0.023** (= our E68) | E(F606W-F814W) | l.1193, orig |
| Wagner-Kaiser et al. 2017 | A_V = 0.105 +- 0.002 (E(B-V) 0.034) | A_V | l.374, orig |
| Valcin et al. 2020 | A_V = 0.06 +- 0.03 (0.019) | A_V | l.807, orig |
| Valcin et al. 2025 | E(B-V) = 0.010 +- 0.006 (R_V 2.85) | E(B-V) | l.1255, orig |
| Simunovic et al. 2023 | A_V = 0.090 +- 0.002 +- 0.028 (0.029) | A_V | l.585, orig |
| Correnti et al. 2016 | E(B-V) 0.04 +0.01/-0.02 | E(B-V) | l.372, orig |
| VandenBerg et al. 2014 (via Correnti) | 0.028 adopted (SFD-based) | | Correnti l.440, orig in Correnti |
| Ying et al. 2025 T7 | E68 0.02 +- 0.01 (both methods); T6: 0.01 / 0.02 | our E68 | sec. 0 |

### 5d. Differential reddening across the ACS field
- **Legnardi et al. 2023, MNRAS 522, 367 (arXiv:2304.05076)**, Table l.323 (`dl/ngc4147/legnardi2023/x/example.tex`, orig): NGC 0104 E(B-V)
  (Harris) 0.04, **sigma(Delta A_F814W) = 0.008 +- 0.001, Delta A_F814W,max (98th-2nd pct) = 0.031 +- 0.004** over their HST field
  (rho 4.1-66.2"; median 8.4"). Converted (L0: A814 = 1.78 E(B-V), E68 = 1.06 E(B-V)): sigma(Delta E(B-V)) ~0.0045, max ~0.017;
  **sigma(Delta E68) ~0.005, max ~0.018**.
- **Bonatto, Campos & Kepler 2013, MNRAS 435, 263 (arXiv:1307.3935)**, Table l.330 (`dl/ngc4147/bonatto2013/x/DifRed_V3.tex`, orig): NGC 104,
  25x25 cells, mean dE(B-V) = **0.028 +- 0.009, max 0.051** (method measures positive offsets relative to the bluest cell; known to
  include photometric/zero-point structure; an upper bound).
- Pancino et al. 2024 (A&A, arXiv:2404.05548; `pancino2024/x/reddening.tex` l.245, 269, orig): the 47 Tuc DR map from Stetson 2019 ground
  photometry is "dominated by instrumental features" (CCD footprints), stars flagged; no DR value usable for 47 Tuc.
- SFD within the ACS field varies by only 0.0007 (0.0318-0.0325), at 6' resolution.
- Summary: differential reddening in the ACS field is small, sigma(E68) <~ 0.005 mag (Legnardi), i.e. well below the mean-E uncertainty.

### 5e. Recommended E(B-V)
Isochrone-independent estimates: SF11 0.0277-0.0279 (field/centre), SFD raw 0.032 (x0.86 = 0.028; x0.88 F99 Table 6 = 0.028),
Gratton 2003 spectroscopic 0.024 +- 0.004 (+ temperature-scale systematic), Na D 0.020 (uncertain), Harris 0.04 (old photometric).
**Recommended E(B-V) = 0.028 +- 0.007 (Johnson/nominal; SF11 scale)**: centred on SF11 = Brogaard's turnoff value; sd covers Gratton's
0.024 and leaves Harris 0.04 at ~1.7 sigma. In E68 (L0: E68 = 1.06 E(B-V) for a nominal/Johnson value, = 0.92 E_SFD):
1.06 x 0.028 = 0.030 (0.92 x 0.0322 = 0.030), **E68 = 0.030 +- 0.008** (sd incl. 4 % coefficient). Audit alternative (1.025): 0.029.

## 6. Part A result: recommended true distance modulus (script `L8_scripts/combine_47tuc.py`, output `combine_47tuc.out`)

Method composites (each with its own systematic; values from sections 1-3):

| method | composite mu0 | sd | basis |
|---|---|---|---|
| Eclipsing binaries | 13.27 | 0.045 | Thompson 2020 L-based 13.290 +- 0.014 and surface-brightness 13.27 +- 0.03 (E32 + V69); Brogaard 2017 V69 13.21 +- 0.06 +- 0.03; sd = Teff-scale systematic (+50 K = +0.036 mag) |
| Gaia parallax, SMC-referenced | 13.27 | 0.035 | Maiz Apellaniz 2021 EDR3 13.28 +- 0.03; Chen 2018 DR2 13.24 +- 0.06 (global-L21 VB21/Cruz Reyes 13.17-13.24 +- 0.09 consistent) |
| Kinematic | 13.26 | 0.06 | BV21 N-body 13.282 +- 0.032 (Gaia), 13.288 +- 0.022 (HST); Baumgardt 2019 13.242 +- 0.020; Watkins 2015 Jeans 13.09 +- 0.04 -> model systematic |
| White dwarfs | 13.30 | 0.10 | Woodley 2012 13.36, Hansen 2013 13.32, Zoccali 2001 13.15; WD mass dependence (~0.15 mag per 0.05 Msun) |
| Subdwarf MS fitting | 13.22 | 0.08 | BV21 Gaia EDR3 subdwarfs (older Hipparcos fits 13.43-13.47, reddening-sensitive) |

- Weighted mean of all five: **13.266 +- 0.023** (chi2_r 0.12); geometric/dynamical only (EB, Gaia, kinematic): 13.268 +- 0.025; EB + Gaia: 13.270 +- 0.028.
- 14 individual values with formal errors: 13.268 +- 0.008 (chi2_r 2.1, Watkins 2015 the outlier); without it 13.276 +- 0.009.
- BV21's mean 13.276 +- 0.015 agrees (it includes ~15 CMD fits, which for 47 Tuc happen to agree).
- **Recommended: mu0 = 13.27 +- 0.04** (Gaussian sd). The sd is set by the method systematics rather than the formal 0.023: the two best
  methods (EB and SMC-referenced Gaia) each have ~0.035-0.045 systematics (Teff scale; magnitude-dependent parallax bias), and they are
  independent, but I keep 0.04 because Brogaard's 13.21 for the same V69 star shows the Teff-scale systematic can be 0.06-0.08.
  Range of the independent evidence: 13.21 (Brogaard EB) to 13.29 (Thompson EB); Watkins 13.09 and Woodley 13.36 are the tails.
- Model-dependent cross-checks (not used): D17 HB 13.19; VdB13 adopted EB 13.25; Dotter 2010 ~13.26; WK17 13.273; Valcin 2020 13.257;
  Valcin 2025 13.263 (BV21 prior); Correnti 2016 13.31; Simunovic 2023 13.250; Ying T7 implied 13.32-13.35 (R 2.68); O'Malley 13.47.
  The isochrone fits scatter 13.19-13.35 around the same centre; Ying's T7 and our posteriors sit at the long end (sec. 7).

## 7. Part C: published ages of 47 Tuc (T7 = listed in Ying et al. 2025 Table 7; "orig" = read in the original)

| # | short ref | age (Gyr) as published | [Fe/H] | distance used/fitted | reddening used/fitted | method / models | data | abs/rel | T7 | where / verified |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Ying+2025 (VB) | **11.89 +- 0.84** | -0.78 +- 0.04 | mu606 13.37 +- 0.05 (fit) | E68 0.02 +- 0.01 (fit) | sCMD Voronoi binning, DSEP MC isochrones | HST ACS GCS | abs | yes | main.tex l.496, orig |
| 2 | Ying+2025 (2D KS) | **11.76 +- 0.76** | -0.77 +- 0.03 | mu606 13.40 +- 0.05 | E68 0.02 +- 0.01 | sCMD 2D KS, DSEP MC | ACS GCS | abs | yes | l.498, orig |
| 3 | Ying+2025 (DEBs) | **11.36 +- 0.81** | -0.77 +- 0.05 | none | none | DSEP MC isochrones vs E32/V69 M-L-R (Thompson 2020) | DEBs | abs | yes | l.500, orig |
| 4 | Ying+2025 T6 (2 pops) | P1 11.91 +- 0.86; P2 12.02 +- 0.87 | -0.78 / -0.79 | 13.39 / 13.36 | 0.01 / 0.02 | chi2 fiducial fits | ACS GCS | abs | no | l.381-394, orig |
| 5 | Brogaard+2017 | **11.8 best; 3-sigma 10.4-13.4**; 12.5 (no O-enh.), 12.75-13.0 (Y primordial); M-L only 11.75 +- 0.5 | -0.70 ([O/Fe] +0.6, Y 0.250) | (m-M)_V 13.30 +- 0.06 (V69); mu0 13.21 | E(B-V) 0.03 nominal | self-consistent VR isochrones vs CMDs + V69 | ground + HST ACS | abs | yes ("10.4 ~ 13.4") | abstract, l.819, 1230-1236, orig |
| 6 | Simunovic+2023 | **12.42 +0.05/-0.05 +- 0.08** | [M/H] -0.5 fixed ([a/Fe] 0, Y 0.28) | (m-M)_V 13.340 +- 0.003 +- 0.004 (fit); mu0 13.250 | A_V 0.090 +- 0.028 (fit) | BASE-9 Bayesian, DSED | GeMS/GSAOI Ks + HST | abs | yes | Table final_results l.575-588, orig |
| 7 | Thompson+2020 | **12.0 +- 0.5** (11.5 +- 0.5 to 12.0 +- 0.5) | -0.75..-0.70, [a/Fe] +0.4, Y ~0.25 | CMD: mu0 13.224 (fig. caption); EB: 13.29 | E(B-V) 0.03 | DSEP isochrones vs E32+V69 M-R + V/(B-V) CMD | DEBs + ground | abs | no | abstract, l.901-905, orig |
| 8 | Thompson+2010 | **11.25 +- 0.21 (rand) +- 0.85 (sys)** | -0.70, [a/Fe] 0.4, Y 0.255 | (m-M)_V 13.35 +- 0.08 | E(B-V) 0.04 | DSEP isochrones vs V69 M-L-R / TO mass | DEB | abs | no | abstract, orig |
| 9 | Hansen+2013 | **9.9 +- 0.7 (95 % conf.)**; 9.7 +- 0.4 (std models); V69 re-analysis 10.39 +- 0.54 (sys) | - | mu0 13.32 +- 0.09 (WD fit) | E(B-V) 0.04 +- 0.02 | WD cooling sequence, Hansen WD models | HST ACS/WFC3 deep | abs | no | nat_astroph.tex l.67, 111, 127, 146; SI l.229, orig |
| 10 | Garcia-Berro+2014, A&A 571, A56 (arXiv:1410.0536) | **~12.0** (LF: 12.5 +- 1.0; colour: 11.5 +- 1.0; joint best 12.5 +- 0.5 per l.534-539) | - | mu0 13.20 (per Brogaard 2017, private comm.) | - | WD cooling (LF, colour, 2D CMD), La Plata-type WD sequences + MC population synthesis (family not checked) | Hansen 2013 HST data | abs | no | 47_T.tex l.534-539, 572, orig |
| 11 | Salaris+2025, MNRAS 541, 1390 (arXiv:2506.20732) | **11.8 +- 0.5** (range 11.3-12.3) | -0.7 progenitors | mu0 13.29 (Thompson 2020 adopted) | E(B-V) 0.024 (Gratton 2003) | WD LF (JWST IR), BaSTI-IAC H-atmosphere WD models (l.239) | JWST NIRCam + HST | abs | no | abstract, l.263-265, 487-490, 575, orig |
| 12 | Zoccali+2001, ApJ 553, 733 | **13 +- 2.5** | - | (m-M)_V 13.27 +- 0.14 (WD vs local WDs) | E(B-V) 0.04 (via Woodley) | WD distance + MSTO | HST WFPC2 | abs | no | abstract, orig |
| 13 | Gratton+2003 | **11.2 +- 1.1** (no diffusion); 10.8 +- 1.1 (diffusion) | -0.66 +- 0.04, [a/Fe] 0.30 | (m-M)_V 13.50 +- 0.08 (subdwarf MSF, binary-corr.) | E(B-V) 0.024 +- 0.004 | MS fitting + Straniero 1997 isochrones | ground UVES/photometry | abs | no | Table 3 l.725-741, l.1116, orig |
| 14 | Dotter+2010 | **12.75 +- 0.50** | -0.70, [a/Fe] 0.2 | DM_F814W 13.30 (fit) (= mu606 13.323) | E(6-8) 0.023 (fit) | DSEP isochrone fit (MSTO-SGB) | ACS GCS | abs | no | Table "age" l.1193, orig |
| 15 | VandenBerg+2013 | **11.75 +- 0.25** (range 11.50-11.75) | -0.76 | (m-M)_V 13.35 (V69 EB re-derived) = (m-M)_F606W 13.34 | E(B-V) 0.032 (SFD) | VR isochrones, "V" method (SGB-TO fit at fixed distance) | ACS GCS | abs | no | Table 2 l.4939; l.1138-1166, orig. EB M-R age 11.0 (Brogaard l.161, sec) |
| 16 | VandenBerg+2014, ApJ 794, 72 | 12.0 | -0.76 | (m-M)_V 13.40 | E(B-V) 0.028 | VR isochrones | ACS GCS | abs | no | via Correnti 2016 l.440 (sec) |
| 17 | Correnti+2016 | **11.6 +- 0.7** | -0.69 +- 0.08 (fit) | mu0 13.31 +0.04/-0.05 (fit) | E(B-V) 0.04 +0.01/-0.02 (fit) | VR isochrones, MS kink + TO, Bayesian grid | HST WFC3/IR | abs | no | Table l.372, orig |
| 18 | Denissenkov+2017 | **13.0** (-0.6 if O +0.2 dex) | -0.70, [a/Fe] +0.4, <Y> 0.271 | (m-M)_V 13.27 (HB synthesis) | E(B-V) 0.026 | VR isochrones at MESA-HB distance | ACS GCS | abs | no | abstract, l.1050-1070, 1900, orig |
| 19 | VandenBerg+2022, (arXiv:2111.02623) | **~12.5** ([a/Fe] 0.4, Y 0.27); **~12.0** with [O/Fe] +0.6 (Y 0.250-0.257 from EB M-R) | -0.70 | (m-M)_V ~13.27-13.30 (D17 / Brogaard) | E(B-V) 0.030 +- 0.01 | VR isochrones with new BCs; EB M-R check | HST UV Legacy (NLP18) | abs | no | l.355-372, 440-457, 500-506, 615-640, orig (no formal error) |
| 20 | Marin-Franch+2009 | normalized **0.96 +- 0.07 (D07_ZW), 1.02 +- 0.07 (D07_CG)**, 1.07 (P04), 1.02 (B94), 1.05 (G00) -> x 12.80 +- 0.17: **12.29 +- 0.92 / 13.06 +- 0.92** | [M/H]_ZW -0.57, _CG -0.64 | relative MSTO (M_606^TO 4.13 +- 0.07) | - | relative MSTO, DSEP (D07) etc. | ACS GCS | rel (scaled) | no | Table GCages l.1605, l.705-708, orig |
| 21 | Forbes & Bridges 2010 | **13.06** (typ. +-0.5) | -0.78 | - | - | = MF09 D07_CG x 12.8 | ACS GCS | abs (scaled rel.) | no | gc.tex l.772, orig |
| 22 | Wagner-Kaiser+2017 | **13.494 +0.006/-0.022** (log age 10.130) | -0.72 fixed; Y 0.271 fit | (m-M)_V 13.378 +- 0.004 (fit) | A_V 0.105 +- 0.002 (fit) | BASE-9 Bayesian, DSED | ACS GCS | abs | no | resTable l.374, orig |
| 23 | O'Malley+2017 | **11.6 +- 2.0** (ISO-P 11.5 +- 2.0, ISO-VC 11.6 +- 2.1) | -0.76 | (m-M)_V 13.56 +- 0.20 (MS fit to parallax subdwarfs) | E(B-V) 0.03 | DSEP MS fitting + SGB age | ACS GCS | abs | no | Table Results l.314, orig |
| 24 | Valcin+2020 | **13.54 +1.03/-0.80** | -0.81 +0.10/-0.14 (fit) | D 4.48 +0.08/-0.11 kpc (fit) | A_V 0.06 +- 0.03 (fit) | Bayesian full-CMD, DSED | ACS GCS | abs | no | l.807, orig |
| 25 | Valcin+2025 (III) | **12.924 +- 0.408** | -0.799 +- 0.037; [a/Fe] 0.414; Y 0.279 | D 4.494 +- 0.027 kpc (BV21 prior) | E(B-V) 0.010 +- 0.006, R_V 2.85 | hierarchical Bayesian, DSED | ACS GCS | abs | no | l.1255, orig |
| 26 | Campos+2016 (via Brogaard) | 11.43 +0.4/-0.2 (Brogaard's extrapolation to (m-M)_V 13.30) | - | (m-M)_V 13.30 | - | WD cooling | HST | abs | no | Brogaard l.1110-1116 (sec) |
| 27 | Fu+2018 (via Simunovic) | 12.0 | - | mu0 13.22 | - | PARSEC, multiple pops | HST | abs | no | Simunovic tab l.611 (sec) |
| 28 | Li+2014 (via Simunovic) | 12.25-12.75 | - | mu0 13.40 +- 0.1 | - | VMC near-IR isochrone fit | VISTA VMC | abs | no | Simunovic tab l.617 (sec) |
| 29 | GASTAG 2026 (arXiv:2606.11121) | 12.5 Gyr isochrone "good match" on MS/SGB (overlay, not a fit) | -0.75, [a/Fe] 0.2, Y 0.25 | mu 13.3 | E 0.035 | 1D/3D-coupled tracks | ACS GCS | abs (illustrative) | no | `dl/m55/gastag2026/x/aa60322-26corr.tex` l.542-551, orig |

Notes: Ying 2025 T7 for 47 Tuc lists only Brogaard 2017 and Simunovic 2023 (no Gontcharov or VandenBerg 2013 entries, unlike the
other clusters). No Gontcharov et al. paper covers 47 Tuc (Gontcharov VIII cluster list checked, `dl/ngc4147/gontcharov8/x/ms2026-0122.tex`).
Kruijssen et al. 2019 (compilation, `Kruijssen+18c.tex` l.497) lists 13.06 +- 0.90 (FB10), 12.75 +- 0.50 (Dotter 2010), 11.75 +- 1.03
(VdB13 with enlarged error). A 2025 A&A binary study of 47 Tuc reportedly found a PARSEC fit of 14.9 Gyr which its authors set aside
(search snippet only; not read, not tabulated).
Spread: modern isochrone / EB / WD ages cluster at 11.6-12.5 Gyr; outliers Hansen 2013 (9.9, WD at mu0 13.32), WK17 (13.5),
Valcin 2020 (13.5), D17 (13.0, short HB distance + low O). The ages move with the adopted distance: at fixed physics ~ -1 Gyr per
+0.1 mag in mu0 for the TO methods (cf. D17 vs VdB13: -0.08 mag -> +1.25 Gyr incl. O change).

## 8. Part D: implications for our fits (L0: A606 = 2.84 E(B-V), E68 = 1.06 E(B-V), R = 2.68 +- 0.10; audit alternative 2.885 / 1.025 / 2.815)

Recommended: **mu0 = 13.27 +- 0.04, E(B-V) = 0.028 +- 0.007** (nominal/Johnson = SF11 scale).

| coefficients | mu606 | sd | E68 | sd |
|---|---|---|---|---|
| L0 (F99 R_V 3.1) | **13.350** | 0.045 | **0.0297** | 0.0075 |
| audit (MIST/CCM89) | 13.351 | 0.045 | 0.0287 | 0.0073 |
| CV14 at V69 Teff (Brogaard fn. 4: R606 2.870, E68 0.987) | 13.350 | 0.045 | 0.0276 | 0.0070 |
| Sirianni 2005 (2.809 / 0.984) | 13.349 | 0.045 | 0.0276 | 0.0070 |

The coefficient choice moves mu606 by <0.002 and E68 by 0.002 (E is small). Add a photometric zero-point term: Brogaard 2017 find the
ACS GCS F606W zero point ~0.04 mag different from their own (l.598-612) and a 0.02-0.03 V vs F606W modulus difference; I add 0.02
in quadrature: **mu606 = 13.35 +- 0.05, E68 = 0.030 +- 0.008.**

Direct cross-checks on our scale (independent of my conversion): Brogaard 2017 V69 (m-M)_F606W = 13.26 +- 0.06 at E_nom 0.03 on their
zero point; +~0.04 on the ACS GCS zero point -> ~13.30 (sec. 1). VdB13 (m-M)_F606W = 13.34 at E(B-V) 0.032 (EB-based). D17 HB:
(m-M)_F606W = 13.264 at E 0.026. Dotter 2010 fit: mu606 13.323, E68 0.023. All lie within 1.0 sigma of 13.35 +- 0.05.

Comparison with our grids, Ying's box and the posteriors (CONTEXT table; audit A3 F7/F8/F9):

| item | mu606 | E68 | implied mu0 (R 2.68) | vs recommended |
|---|---|---|---|---|
| our grid (tuc_final_mc / W14v7) | 13.15-13.55 | 0-0.05 | | covers mu606 +-4 sigma; E top 0.05 = +2.5 sigma |
| Ying Table 4 box (D17 + Brogaard) | 13.15-13.45 | 0-0.05 ("E(V-I)") | | top 13.45 = +2.0 sigma: cuts the long-distance tail |
| our "_D17" posterior cut | <= 13.45 | | | 10-12 % of weight on the cut (F7) |
| Ying T7 2D KS | 13.40 +- 0.05 | 0.02 +- 0.01 | 13.346 | mu606 +1.0 sigma, E -1.25 sigma, mu0 +1.9 sigma |
| Ying T7 VB | 13.37 +- 0.05 | 0.02 +- 0.01 | 13.316 | mu0 +1.2 sigma |
| DSEP4 _D17 posterior | 13.390 | 0.020 | 13.336 | mu0 +1.7 sigma (age 11.72 +- 0.66) |
| W14v7 _D17 posterior | 13.383 | 0.024 | 13.319 | mu0 +1.2 sigma (age 11.87 +- 0.61) |

- Both our fits and Ying's sit ~0.05-0.07 mag beyond the literature true modulus and at slightly lower E68 than the literature, i.e.
  along the age-distance valley on the young side. The audit's F9 tests already bracket what the literature prior does (they used
  BV21 13.276, which equals my 13.27): pinning mu0 to 13.276 +- 0.05 gives DSEP4 12.29 +- 0.45, W 12.14 +- 0.51; a Gaussian mu0 prior
  (sd 0.04) gives 12.14 / 12.11; the SFD x 0.86 window (mu606 13.357, E68 0.029 -- essentially my recommendation) gives 11.86 +- 0.41 /
  12.01 +- 0.38; the Harris window (E68 0.041) gives 11.32 / 11.53. **Expected effect of the literature prior: +0.15 to +0.4 Gyr
  (47 Tuc -> ~12.0 Gyr)**; the remaining uncertainty is dominated by E(B-V) (0.024 vs 0.04 is worth ~0.5 Gyr, audit F9).
- The literature E68 (0.030 +- 0.008) is inside the current grid; the box should not be allowed to drift to E68 ~0 or ~0.05 without a
  prior, because R = 2.68 couples them: dE68 = +0.01 at fixed mu606 lowers mu0 by 0.027.

### Box and Gaussian prior proposal (for the later one-rule-for-all-clusters agent)
- **Gaussian prior (preferred):** on the cell's implied true modulus mu0 = mu606 - 2.68 E68: N(13.27, 0.04); and on E68: N(0.030, 0.008)
  (equivalently mu606 ~ N(13.35, 0.05) with the correlation implied by R). This uses the geometric/dynamical distance (EB + SMC-referenced
  Gaia + kinematics) and the dust-map/spectroscopic reddening only.
- **Box (3 sigma):** mu606 13.20-13.50, E68 0.00-0.055 (0.030 +- 0.024, floored at 0); or in implied-mu0 form mu0 13.15-13.39 with
  E68 0.006-0.054. The existing grid (13.15-13.55, 0-0.05) already contains the 3-sigma mu606 box; E68 top 0.054 vs grid 0.050 is not
  binding (posterior weight at E >= 0.045 is ~0, F8). **No new grid runs are needed for 47 Tuc.**
- **2-sigma box** (if the rule is 2 sigma): mu606 13.25-13.45, E68 0.014-0.046 -- note the mu606 top equals Ying's 13.45, so Ying's
  Table 4 box is effectively a 2-sigma literature box on the long side but 4 sigma on the short side.
- Rationale: 47 Tuc has the best isochrone-independent distance of all eight clusters (two EBs with 4 components + SMC-referenced
  Gaia parallax + N-body kinematics agree at 13.27 +- 0.01 formally); the residual systematics (EB Teff scale, Gaia magnitude-dependent
  bias, ACS zero point) justify 0.04-0.05, not 0.015 (BV21 formal).

## 9. Part E: composition (spectroscopic [Fe/H], [alpha/Fe])

| source | [Fe/H] | [alpha/Fe] | method | where / verified |
|---|---|---|---|---|
| Ying 2025 Table 4 prior | N(-0.77, 0.05) | N(0.31, 0.05) | priors (Cordero 2014, Koch & McWilliam 2008, Wang 2017) | main.tex l.200-205, orig |
| Carretta et al. 2009 (A&A 508, 695 scale; UVES + GIRAFFE) | **-0.768** | **0.42** (Carretta 2010 <[alpha/Fe]>, mean of [Mg/Fe]max, [Si/Fe]min, [Ca/Fe]) | high-res RGB, Fe I | Meszaros 2020 VizieR table3 col [Fe/H]C; Carretta 2010 (`dl/m55/carretta2010/x/carretta.tex`) l.739 and l.802, orig; individual stars `carretta2009uves/x/12097.tex` l.468-472 |
| Cordero et al. 2014, ApJ 780, 94 (arXiv:1311.1541) | **-0.79 +- 0.09** (164 RGB) | **~0.3** | Hydra + FLAMES, EW vs Arcturus | abstract, `dl/47tuc/cordero2014/x/47Tuc_paper2.tex`, orig |
| Koch & McWilliam 2008, AJ 135, 1551 (arXiv:0802.2103) | **-0.76 +- 0.01 +- 0.04** (LTE; 8 RGB + 1 TO) | **0.41** (O, Mg, Si, Ca, Ti; l.650); Si, Ca, Ti ~0.37 (l.911) | MIKE, line-by-line differential to Arcturus | abstract, `dl/47tuc/koch2008/x/ms.tex`, orig |
| Gratton et al. 2003 | **-0.66 +- 0.04** | **0.30 +- 0.02** | UVES TO/SGB, differential to subdwarfs | Table 3 l.731-733, orig |
| Meszaros et al. 2020, MNRAS 492, 1641 (APOGEE DR16) | **-0.626** (scatter 0.107, err 0.082) | (Mg+Al+Si)/Fe 0.393 | H-band BACCHUS | VizieR J/MNRAS/492/1641 table3 row 1, `dl/m55/meszaros2020_vizier/table3.tsv`, orig |
| Pancino et al. 2017 (Gaia-ESO; via Meszaros table3) | -0.71 | - | GES | sec |
| Wang et al. 2017 (A&A; journal page not verified) | -0.82 (mean of Fe I NLTE and Fe II, AGB+RGB) | - | FLAMES | `dl/m55/wang2017/x/Wang_2017AA_GCs-AGB-RGB.tex` l.380, orig |
| Harris 2010 | -0.72 | - | compilation | mwgc.dat l.253, orig |
| Brogaard 2017 / Thompson 2020 (EB+CMD consistency) | -0.70 favoured ("< -0.75 strongly disfavoured") | +0.4, [O/Fe] +0.6 | model consistency (not spectroscopic) | Thompson 2020 l.941-944, Brogaard abstract, orig |
| Brogaard 2017 commented list (LaTeX comment, l.1126-1130) | Johnson 2015 -0.68 (AGB), Lapenna 2014 -0.83 (Fe II), Thygesen 2014 -0.78 | - | | sec |

- Spectroscopic [Fe/H] spans -0.63 (APOGEE) to -0.83; the high-resolution optical RGB studies cluster at -0.76 to -0.79. Ying's prior
  N(-0.77, 0.05) matches them; a fair sd including APOGEE/Gratton/EB preferences would be ~0.07. [alpha/Fe] estimates 0.30-0.42:
  Ying's 0.31 +- 0.05 sits at the low end (Koch 0.41, Carretta 0.42, EB consistency +0.4); a prior ~0.35 +- 0.07 would cover them.
- Since higher [Fe/H] and higher [alpha/Fe] (more CNO) both lower the inferred age at fixed distance (D17, VdB22: +0.2 dex O -> -0.5 to
  -0.6 Gyr), the composition prior moves along the same diagonal as the distance.

## 10. Summary

- **Distance (Part A):** isochrone-independent methods agree: eclipsing binaries (Thompson 2020 13.29 / 13.27; Brogaard 2017 13.21),
  SMC-referenced Gaia parallax (Maiz Apellaniz 2021 13.28 +- 0.03; Chen 2018 13.24 +- 0.06), N-body kinematics (BV21 13.28-13.29;
  Baumgardt 2019 13.24). **Recommended mu0 = 13.27 +- 0.04** (formal 0.023). BV21's 13.276 +- 0.015 combines Gaia parallax, Gaia and HST
  kinematic distances, its own subdwarf fit, star counts and 27 literature moduli, ~15 of them CMD/ZAHB fits; for 47 Tuc it agrees with
  the independent value but its error is formal.
- **Reddening (Part B):** SFD 0.0324 centre / 0.0322 ACS field; SF11 0.0279 / 0.0277 (IRSA today); Gratton 2003 spectroscopic 0.024 +- 0.004;
  Na D 0.020; Harris 0.04. **Recommended E(B-V) = 0.028 +- 0.007**. Differential reddening in the ACS field is small: sigma(E68) ~0.005
  (Legnardi 2023).
- **Our scale (Part D):** **mu606 = 13.35 +- 0.05, E68 = 0.030 +- 0.008** (L0 coefficients; the audit's coefficients give the same to
  0.001-0.002). Our _D17 posteriors (13.39/0.020, 13.38/0.024) and Ying T7 (13.40/0.02, 13.37/0.02) imply mu0 13.32-13.35, which is
  +1.2 to +1.9 sigma long. A literature prior should raise the 47 Tuc age by ~0.15-0.4 Gyr (audit F9 variants: 11.9-12.3 Gyr).
  Proposed: Gaussian mu0_implied N(13.27, 0.04) x E68 N(0.030, 0.008); 3-sigma box mu606 13.20-13.50, E68 0-0.055, which the existing grid
  already contains, so no new runs are needed.
- **Ages (Part C):** 29 entries. Ying T7 lists Brogaard 2017 (10.4-13.4; best 11.8) and Simunovic 2023 (12.42 +- 0.05 +- 0.08). Modern
  EB, WD and isochrone ages cluster at 11.6-12.5 Gyr (Thompson 2020 12.0 +- 0.5, Salaris 2025 JWST WD 11.8 +- 0.5, VdB13 11.75 +- 0.25,
  Correnti 2016 11.6 +- 0.7, Dotter 2010 12.75 +- 0.5, Valcin 2025 12.92 +- 0.41). The outliers are Hansen 2013 (9.9), WK17 and
  Valcin 2020 (13.5), and D17 (13.0).
- **Composition (Part E):** high-resolution [Fe/H] -0.76 to -0.79 (Carretta, Koch & McWilliam, Cordero), with APOGEE at -0.63 and
  Gratton at -0.66. [alpha/Fe] is 0.30-0.42. Ying's priors N(-0.77, 0.05) and N(0.31, 0.05) are reasonable; the [alpha/Fe] prior sits at
  the low end.
- **Not verified / not done:** Planck and 3D maps were not queried; they are not expected to matter at b = -45. Wagner-Kaiser 2017's row
  was read in the arXiv table, but the journal table was not seen. Secondary values come from compilations (Woodley T1, Simunovic
  table, BV21 distab) and are marked "sec". Some journal volume/page references are from memory and are marked as such in the JSON.

Files: `L8_47Tuc.json`; scripts in `L8_scripts/` (`combine_47tuc.py` and its output, `write_json.py`); downloads in `dl/47tuc/`.


## F1_final addendum (2026-12-11; CRITIC.md fixes 1, 3, 7)
- Thompson+2020 (MNRAS 492, 4254, arXiv:2001.01481) age row: the distance is the paper's 4.55 +- 0.03 kpc = mu0 13.29 (l.773-776; individual stars 13.283-13.306). 13.224 appears only in a figure caption (l.964), for the CMD comparison behind the 12.0 Gyr; the `ages` entry (index 6) now says so (CRITIC fix 7).
END OF REPORT
