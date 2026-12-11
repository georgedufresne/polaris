import json
D=lambda value,kind,es,esy,method,ind,red,src,where,ver,notes: dict(value=value,kind=kind,err_stat=es,err_sys=esy,method=method,isochrone_independent=ind,reddening_assumed=red,source=src,where=where,verified_in_original=ver,notes=notes)
R=lambda ebv,err,scale,method,ind,src,where,ver,notes: dict(ebv=ebv,err=err,scale=scale,method=method,isochrone_independent=ind,source=src,where=where,verified_in_original=ver,notes=notes)
def A(age,es,esy,txt,feh,dist,red,method,models,data,short,src,where,ver,notes="",rel="absolute"):
    return dict(age=age,err_stat=es,err_sys=esy,err_text=txt,feh=feh,distance=dist,reddening=red,method=method,models=models,data=data,short_ref=short,source=src,where=where,in_ying2025_table7=False,absolute_or_relative=rel,verified_in_original=ver,notes=notes)
G08="Grundahl et al. 2008, A&A 492, 171, arXiv:0810.2407"; B11="Brogaard et al. 2011, A&A 525, A2, arXiv:1009.5537"
B12="Brogaard et al. 2012, A&A 543, A106, arXiv:1205.4071"; B21a="Brogaard et al. 2021, A&A 649, A178, arXiv:2104.14330"
B21b="Brogaard, Arentoft, Jessen-Hansen & Miglio 2021, MNRAS 507, 496, arXiv:2108.03869"
BA11="Basu et al. 2011, ApJL 729, L10, arXiv:1102.2231"; WU14="Wu, Li & Hekker 2014, ApJ 786, 10, arXiv:1403.5838"
K18="Kallinger, Beck, Stello & Garcia 2018, A&A 616, A104, arXiv:1805.06249"; HR23="Hunt & Reffert 2023, A&A 673, A114, arXiv:2303.13424 (VizieR J/A+A/673/A114)"
CG20="Cantat-Gaudin et al. 2020, A&A 640, A1 (VizieR J/A+A/640/A1)"; D21="Dias et al. 2021, MNRAS 504, 356 (VizieR J/MNRAS/504/356)"
AN15="An, Terndrup, Pinsonneault & Lee 2015, ApJ 811, 46, arXiv:1509.01620"; AN19="An et al. 2019, ApJ 879, 81, arXiv:1904.00122"
VDB14="VandenBerg, Bergbusch, Ferguson & Edvardsson 2014, ApJ 794, 72, arXiv:1409.1283"; C99="Chaboyer, Green & Liebert 1999, AJ 117, 1360, arXiv:astro-ph/9812097"
ATT07="Anthony-Twarog, Twarog & Mayer 2007, AJ 133, 1585, arXiv:astro-ph/0612549"; BED08="Bedin et al. 2008, ApJ 678, 1279, arXiv:0801.1346"
DUF26="Dufresne et al. 2026, arXiv:2605.21682"; CHI26="Chi et al. 2026, ApJ 1003, 180"; MCK19="McKeever, Basu & Corsaro 2019, ApJ 874, 180, arXiv:1903.00497"
BV21="Baumgardt & Vasiliev 2021, MNRAS 505, 5957, arXiv:2105.09526"; GR19="Green et al. 2019, ApJ 887, 93, arXiv:1905.02734"
dist=[
 D(13.51,"(m-M)_V",0.06,None,"EB V18p/V18s/V20p: radii + spectroscopic Teff + MARCS BC_V",True,"none (reddening-independent apparent V modulus)",B12,"Table absdim (11.tex l.150-176), l.187",True,"Same value as Paper I; error dominated by Teff scale (~100 K incl. 70 K systematic). Best direct constraint."),
 D(13.01,"mu0",0.08,None,"EB V18p/V18s/V20p, A_V = 3.09 E(B-V)",True,"E(B-V)=0.160+-0.025",B11,"Sect. 7 l.889; abstract",True,"d = 4.01 +- 0.14 kpc; mu0 depends on adopted E(B-V): 13.08 for E 0.14."),
 D(13.46,"(m-M)_V",0.10,None,"EB V20, Teff from (V-I)_0 colour calibration",True,"E(B-V)=0.15+-0.02",G08,"abstract (0749MAIN.tex l.74-75), Table 9",True,"V-M_V 13.44+-0.09 (p), 13.48+-0.10 (s); superseded by Brogaard spectroscopic-Teff values."),
 D(13.00,"mu0",0.11,None,"EB V20",True,"E(B-V)=0.15",G08,"Sect. 6 l.785-795; Table 9",True,"4000 pc, 'robust accuracy of 5 %'."),
 D(13.111,"mu0",0.010,0.09,"Gaia DR3 parallax, per-star Lindegren+21 zero point, maximum-likelihood cluster distance (2062 members)",True,"none (geometric)",HR23,"VizieR clusters: dist16/50/84 = 4170.3/4189.4/4208.7 pc; method source.tex l.251",True,"Raw mean plx 0.21538 (13.334). Baumgardt & Vasiliev 2021 find L21 overcorrects by ~0.007 mas -> 13.175; spatially correlated sys ~0.01 mas = +-0.09 mag."),
 D(13.13,"mu0",0.05,0.13,"Gaia EDR3 parallax (L21-corrected) of Kepler giant members, plx 0.237+-0.006 mas",True,"none (geometric)",B21b,"Sect. 6 (NGC6791-main.tex l.464)",True,"Paper writes 'mmag' for mas; sys = possible extra 15 uas (Stassun & Torres 2021), called an upper limit."),
 D(13.14,"mu0",None,0.10,"Gaia adopted in this report: midpoint of L21 (13.111) and L21-0.007 mas (13.175)",True,"none","this report (HR23 + BV21 offset)","Part A3",True,"Combined Gaia value used in the joint fit."),
 D(13.58,"mu0 (raw DR2 plx 0.192)",None,None,"Gaia DR2 mean parallax, no zero-point correction",True,"none",CG20,"VizieR table1: plx 0.192 (s 0.084)",True,"DR2 zero point ~0.03-0.05 mas: not usable; with +0.029 mas 13.28."),
 D(13.3,"mu0",0.8,None,"Gaia DR2 parallaxes of asteroseismic RGB members",True,"none",AN19,"l.123",True,"DR2 spatially correlated error."),
 D(13.11,"mu0",0.06,None,"Kepler asteroseismology, grid-based (Dnu, numax, photometric Teff), common distance",True,"E(B-V)=0.16 (mu0 13.22/13.17/13.11/13.09/13.04/12.98 for E 0.10/0.125/0.16/0.18/0.20/0.25)",BA11,"abstract l.79; l.356; Table tab:dep",True,"Scaling-relation/grid systematics not included; Teff from colour."),
 D(13.09,"mu0",0.10,None,"Kepler asteroseismology, new Dnu-numax-Teff-L relation",True,"E(B-V)=0.16+-0.025",WU14,"abstract l.141; l.581",True,"(m-M)_V 13.59+-0.06; classical relation 13.08+-0.08."),
 D(13.11,"mu0",0.03,None,"Kepler asteroseismology with non-linear scaling relations, Teff from APOKASC",True,"E(B-V) 0.15 (priv. comm. per Brogaard 2021)",K18,"abstract l.96; l.660-667; Table l.699",True,"Error = spread of individual values; d = 4.19+-0.06 kpc."),
 D(13.01,"mu0",0.07,None,"Kepler asteroseismology ((m-M)_V 13.51+-0.02 as tabulated)",True,"E(B-V)=0.16+-0.02","Miglio et al. 2012, MNRAS 419, 2077","Wu+14 Table table_liter (wu.tex l.212)",False,"Secondary; likely tied to the EB distance (unverified)."),
 D(13.04,"mu0",0.08,None,"MS fitting with empirically calibrated YREC isochrones",False,"E(B-V)=0.105+-0.014 (fitted)",AN15,"abstract; l.238; l.339",True,"Model-dependent."),
 D(13.42,"(m-M)_V",None,None,"BV+VI isochrone fit (13.30-13.45 acceptable)",False,"E(B-V)=0.10 (0.08-0.13)",C99,"abstract",True,"Model-dependent."),
 D(13.55,"(m-M)_V",None,None,"Victoria-Regina 2014 isochrone fit to V,V-J + EB M-R",False,"E(B-V)=0.14 (SF11 0.133)",VDB14,"Sect. subsec:n6791 l.801-806",True,"Model-dependent; CV14 alternative mu0 13.05 for E 0.16 (early-type convention)."),
 D(13.05,"mu0",None,None,"Casagrande & VandenBerg 2014 isochrone fit to BVIJ+ugriz",False,"E(B-V)=0.16 (early-type nominal)","Casagrande & VandenBerg 2014, MNRAS 444, 392 (as quoted by VandenBerg+14)","VandenBerg+14 l.806-811",False,"Dufresne 2026 attributes this 13.05 to VandenBerg 2014."),
 D(13.50,"(m-M)_V",None,None,"isochrone fit to HST ACS F606W/F814W",False,"E(B-V)=0.17",BED08,"text l.736-738",True,"Model-dependent."),
 D(13.60,"(m-M)_V",0.15,None,"several isochrone sets, differentially adjusted",False,"E(B-V)=0.15",ATT07,"abstract; l.176 (13.6+-0.1)",True,"Model-dependent."),
 D(13.05,"mu0",None,None,"PARSEC v2.0 chi2 fit to the Gaia DR3 MS",False,"A_G 0.65 (E(B-V)~0.25 for R_V 3.1)",CHI26,"chi2026.txt l.349-352",True,"Model-dependent."),
 D(13.13,"mu0 (photometric NN)",None,None,"neural-network CMD fit (16-84 %: 12.96-13.28)",False,"A_V 0.654 (fitted)",HR23,"VizieR MOD16/50/84",True,"Model-dependent."),
 D(13.24,"mu0 (4447+-103 pc)",None,None,"isochrone fit to Gaia DR2",False,"A_V 0.313+-0.028",D21,"VizieR table12",True,"Model-dependent."),
 D(13.333,"apparent G modulus (labelled (m-M)_V)",0.058,None,"sCMD x DEB, Monte Carlo DSEP isochrones, MIST [Fe/H]=-3 BCs",False,"code E 0.183+-0.024 (fitted)",DUF26,"l.897-898; Table 4",True,"Implied code mu0 12.83, 0.25 mag nearer than the isochrone-independent value: consistent with the fehm300 BC shifts (audit F34)."),
]
red=[
 R(0.1559,None,"SFD98 raw","IRSA dust service, reference pixel at 290.2200 +37.7743","isochrone_independent" and True,"Schlegel, Finkbeiner & Davis 1998 via IRSA","dl/ngc6791/irsa_dust/center_r2.xml refPixelValueSFD",True,"Cluster is 0.8 kpc above the plane: full column applies. Mean within 10' 0.155 (sd 0.004), within 30' 0.150 (sd 0.015)."),
 R(0.1341,None,"SF11 (0.86 x SFD)","IRSA dust service","isochrone_independent" and True,"Schlafly & Finkbeiner 2011 via IRSA","center_r2.xml refPixelValueSandF",True,"F99-nominal scale per L0: 0.880 x SFD = 0.137."),
 R(0.137,0.015,"F99 nominal (0.880 x SFD, L0)","SFD x SF11 Table 6 normalisation",True,"this report + L0_conversions","Part B1",True,"Used in the joint fit; +-10 % normalisation systematic (SF11)."),
 R(0.137,0.013,"Bayestar19 x 0.884 (approximately true/nominal scale)","Bayestar19 3D map at Kepler giants' parallax distances: E 0.14-0.17 (+-0.02) -> E(B-V) 0.124-0.150",True,B21b+" citing "+GR19,"NGC6791-main.tex l.454-456; Green+19 bayestar2019.tex l.399 (unit scale)",False,"Map not queried (API timeout); value read in Brogaard 2021 only."),
 R(0.160,0.025,"TO stars' own Johnson B-V excess","photometric Teff (Casagrande+10, MARCS) matched to spectroscopic Teff of V18p, V18s, V20p",True,B11,"Sect. 6 (15503.tex l.846); abstract",True,"Nominal-scale equivalent 0.160/0.91 = 0.176."),
 R(0.153,0.050,"Johnson (Munari & Zwitter 1997 calibration)","interstellar Na I D1 EW 0.354+-0.010 A in combined binary spectra",True,B11,"l.872",True,""),
 R(0.155,0.016,"Johnson (from E(b-y)=0.113+-0.012)","vbyCaHbeta photometry of TO stars, revised high-metallicity calibration",True,ATT07,"abstract (n6791.tex l.14)",True,"Traditional calibration gave 0.225 (superseded)."),
 R(0.178,None,"TO-own (V18)","V18 spectroscopic Teff vs B-V with Casagrande & VandenBerg 2014 BCs",True,B21b,"l.254",True,"They adopt 0.16."),
 R(0.13,0.03,"nominal (A_V=3.1E)","EB-predicted RGB parallax vs Gaia EDR3 parallax",True,B21b,"l.467",True,"0.10-0.16 not excluded."),
 R(0.119,0.037,"nominal","EB (m-M)_V 13.51 combined with Gaia mu0 13.14 (this report)",True,"this report","Part A5",True,"Gaia+EB only."),
 R(0.15,0.02,"Johnson (adopted)","adopted from ATTM07 + SFD",True,G08,"l.813",True,"Adopted value."),
 R(0.14,0.02,"Johnson (isochrone V-I fits, E(V-I)/E(B-V)~1.35)","isochrone fits to V,V-I CMD",False,B12,"l.489",True,"Model-dependent."),
 R(0.105,0.014,"nominal (zero-colour)","MS fitting, calibrated YREC isochrones",False,AN15,"abstract",True,"Model-dependent."),
 R(0.10,None,"Johnson","BV+VI isochrone fit (0.08-0.13)",False,C99,"abstract",True,"Model-dependent."),
 R(0.14,None,"Johnson","Victoria-Regina 2014 fit",False,VDB14,"l.801-806",True,"CV14 alternative 0.16 (early-type nominal)."),
 R(0.17,None,"Johnson","isochrone fit to HST ACS",False,BED08,"l.736-738",True,"Model-dependent."),
 R(0.25,None,"A_V/3.1 from A_G 0.65","PARSEC fit to Gaia DR3 MS",False,CHI26,"l.349-360",True,"Model-dependent; high."),
 R(0.226,None,"A_V/3.1 (A_V 0.70)","ANN, Gaia DR2",False,CG20,"VizieR AVNN",True,"Brogaard 2021 Paper III argues this is an artefact."),
 R(0.211,None,"A_V/3.1 (A_V 0.654; 16-84 % 0.137-0.280)","NN, Gaia DR3",False,HR23,"VizieR AV16/50/84",True,"Model-dependent."),
 R(0.101,None,"A_V/3.1 (A_V 0.313+-0.028)","isochrone fit Gaia DR2",False,D21,"VizieR table12",True,"Model-dependent."),
 R(0.17,0.03,"E(BP-RP)/1.30 (E(BP-RP)=0.22+-0.04)","PARSEC isochrone fit, Gaia DR3 + BV","False"=="x","Ahmed 2025, MNRAS 543, 1584","abstract via listing page",False,"Secondary, unverified."),
 R(0.183,0.024,"code scale (E(BP-RP)/1.339)","sCMD x DEB fit, MIST [Fe/H]=-3 BCs",False,DUF26,"l.897-898",True,"Inflated by the BC colour error (F34): -0.050 in BP-RP at the TO = +0.037 in code E."),
]
for r in red:
    if isinstance(r["isochrone_independent"],str): r["isochrone_independent"]=False
ages=[
 A(8.46,0.66,None,"8.46 +- 0.66 Gyr",0.280,"DM_G 13.333 +- 0.058 (apparent G, labelled (m-M)_V)","code E(B-V) 0.183 +- 0.024","sCMD (2D KS) x DEB","Monte Carlo DSEP isochrones (OG legacy, MC off per audit), MIST [Fe/H]=-3 BCs","Gaia DR3 1182 stars + V18/V20","Dufresne+2026",DUF26,"l.897-898; Table 4",True,"Audit: fehm300 BCs (+0.4-0.8 Gyr), no overshoot, no binaries; mock-recovery box edge-truncated."),
 A(8.37,0.70,None,"8.37 +- 0.70 Gyr",0.277,"13.337 +- 0.062 (apparent G)","code 0.182 +- 0.026","sCMD only","same","Gaia DR3","Dufresne+2026 sCMD",DUF26,"l.595; Table 4",True),
 A(8.38,0.78,None,"8.38 +- 0.78 Gyr",0.275,"-","-","DEB only","same","V18, V20","Dufresne+2026 DEB",DUF26,"l.598; Table 4",True),
 A(8.3,0.3,0.7,"8.3 +- 0.3 Gyr (fit); +-0.2 diffusion; +0.2 prolonged SF; +0.7 if [CNO/Fe]=-0.3",0.35,"(m-M)_V 13.51 +- 0.06 (EB)","E(B-V) 0.14 +- 0.02","EB mass-radius + SGB V magnitude","Victoria-Regina, DSEP (Y=0.30+-0.01)","V18, V20 + BVI CMD","Brogaard+2012",B12,"abstract; l.526",True),
 A(8.3,0.3,None,"8.3 +- 0.3 Gyr",0.35,"(m-M)_V 13.51","-","EB + SB2 subgiant V56","isochrones (Victoria-Regina)","V18, V20, V56","Brogaard+2021",B21a,"abstract l.130; l.377-380",True),
 A(7.0,None,None,"best current estimate 7.0 Gyr (Y=0.30)",0.29,"(m-M)_V 13.51","0.160","EB M-R, TL, CMD","various","V18, V20, V80","Brogaard+2011",B11,"l.1224-1227",True,"Superseded by Paper II."),
 A(7.7,0.5,None,"7.7 +- 0.5 Gyr (VRSS)",0.40,"(m-M)_V 13.46","0.15","V20 mass-radius","Victoria-Regina (VRSS)","V20","Grundahl+2008 VRSS",G08,"abstract l.79-80",True),
 A(8.2,0.5,None,"8.2 +- 0.5 Gyr (Y2)",0.40,"(m-M)_V 13.46","0.15","V20 mass-radius","Yonsei-Yale","V20","Grundahl+2008 Y2",G08,"abstract l.79-80",True),
 A(9.0,0.5,None,"9.0 +- 0.5 Gyr (BaSTI)",0.40,"(m-M)_V 13.46","0.15","V20 mass-radius","BaSTI","V20","Grundahl+2008 BaSTI",G08,"abstract l.79-80",True),
 A(8.2,0.3,None,"8.2 +- 0.3 Gyr (Y0 0.297 +- 0.003)",None,"-","-","individual-mode asteroseismology, 27 RGB stars","MESA + GYRE grid","Kepler","McKeever+2019",MCK19,"abstract; l.279",True),
 A(8.5,1.1,None,"8.5 +- 1.1 Gyr (Y0 0.299 +- 0.011)",None,"-","-","EB modelling","MESA grid","V18, V20","McKeever+2019 EB",MCK19,"l.252",True),
 A(10.1,0.9,None,"10.1 +- 0.9 Gyr",0.38,"mu0 13.11 +- 0.03","(0.15)","grid-based asteroseismology, non-linear scaling relations","BaSTI-type grid","Kepler giants","Kallinger+2018",K18,"Table l.699; l.708",True,"Disputed by Brogaard 2021 (inconsistent with EB primaries)."),
 A(8.0,0.5,None,"8.0 +0.8/-0.6 (YY); range 6.8-8.6 over grids",0.29,"mu0 13.11 +- 0.06","0.16","grid-based asteroseismology","YREC 8.6+-0.5; YREC high-Y 7.3+0.7/-0.4; YY 8.0+0.8/-0.6; Dotter 7.2+0.8/-0.4; Marigo 6.8+-0.4","Kepler Q1-Q3","Basu+2011",BA11,"l.86-87; l.486-489; Table tab:dep",True,"Strong E dependence: YY 9.2 (E 0.10) to 6.0 (E 0.25)."),
 A(9.5,0.3,None,"9.5 +- 0.3 Gyr (non-diffusion; ~1 Gyr too old possible)",0.42,"mu0 13.04 +- 0.08","0.105 +- 0.014","MS fitting + isochrone age","calibrated YREC","BVIJHK, SDSS","An+2015",AN15,"abstract; l.339",True),
 A(8.5,None,None,"8.5 Gyr",0.30,"(m-M)_V 13.55","0.14","isochrone fit V,V-J + EB M-R","Victoria-Regina 2014 (AGS09, Y 0.28)","Brasseur+10 VJ","VandenBerg+2014",VDB14,"l.801-806",True,"Dufresne 2026 Table 4 lists this 8.5 with mu0 13.05/E 0.16 (those are CV14's)."),
 A(8.0,None,None,"8.0 Gyr",0.35,"(m-M)_V 13.55","0.14","isochrone fit","Victoria-Regina 2014 (GS98, Y 0.30)","same","VandenBerg+2014 GS98",VDB14,"l.844-846",True),
 A(8.0,0.5,None,"8.0 +- 0.5 Gyr",0.4,"(m-M)_V 13.42 (13.30-13.45)","0.10 (0.08-0.13)","BV+VI isochrone fit","Chaboyer (Yale-type) models, Y 0.31","Montgomery+94, Kaluzny & Rucinski 95","Chaboyer+1999",C99,"abstract",True),
 A(7.0,1.0,None,"7.0 +- 1.0 Gyr",0.45,"(m-M) 13.60 +- 0.15","0.155 +- 0.016","isochrone comparison (several sets)","Padova, Y2, Stetson+03 sets","vbyCaHbeta + BV","Anthony-Twarog+2007",ATT07,"abstract",True),
 A(8.5,None,None,"8.5 Gyr",0.37,"mu0 13.0","0.14","isochrone fit","VandenBerg 2005","CFHT","Kalirai+2007","Kalirai et al. 2007, ApJ 671, 748, arXiv:0705.0977","l.380-384",True),
 A(8.0,None,None,"TO age ~8 Gyr",0.40,"(m-M)_V 13.50","0.17","TO isochrone fit","BaSTI-type","HST ACS","Bedin+2008 TO",BED08,"l.736-738",True),
 A(6.0,None,None,"WD ~6 Gyr (peak 28.2) or ~4 Gyr (peak 27.4)",0.40,"(m-M)_V 13.50","0.17","WD cooling LF","CO/He WD models","HST ACS","Bedin+2008 WD",BED08,"l.748-750",True,"Superseded by 22Ne physics."),
 A(2.4,None,None,"~2.4 Gyr (WD); TO 8-9 Gyr",0.26,"(m-M)_F606W 13.44","E(F606W-F814W) 0.14","WD cooling sequence","DA WD isochrones","HST ACS","Bedin+2005","Bedin et al. 2005, ApJL 624, L45, arXiv:astro-ph/0503397","abstract l.51; l.150-156",True,"Superseded."),
 A(8.0,0.2,None,"~8 Gyr WD cooling age (LF chi2 precision +-0.2); MSTO 8.0 +- 0.4 adopted",0.4,"(m-M)_F606W 13.44","-","WD cooling with 22Ne sedimentation + C/O phase separation","LPCODE WD sequences","Bedin+08 HST","Garcia-Berro+2010","Garcia-Berro et al. 2010, Nature 465, 194, arXiv:1005.2272","paper.txt l.112-116, l.286-291",True),
 A(8.75,None,None,"8.5-9 Gyr (b20 opacities); 7-10 degenerate (c07)",0.3,"(m-M)_V 13.50","0.15","WD LF with 22Ne distillation","Salaris/BaSTI WD models (Blouin distillation)","Bedin+08 HST","Salaris+2024","Salaris, Blouin, Cassisi & Bedin 2024, A&A, arXiv:2403.02790","a2403.02790.txt l.728-746",True,"Range, midpoint given."),
 A(8.0,None,None,"8.0 Gyr (best PARSEC isochrone)",0.30,"mu0 13.05","A_G 0.65","chi2 MS isochrone fit","PARSEC v2.0","Gaia DR3","Chi+2026",CHI26,"l.349-352",True),
 A(8.2,0.5,None,"8.2 +- 0.5 Gyr",None,"DM ~13.1","E(BP-RP) 0.22 +- 0.04","isochrone fit","PARSEC","Gaia DR3 + BV","Ahmed+2025","Ahmed 2025, MNRAS 543, 1584 (doi:10.1093/mnras/staf1469)","abstract via listing page",False,"Secondary."),
 A(6.31,None,None,"log t = 9.80",None,"DMNN 13.13","A_V 0.70","ANN on Gaia DR2","ANN trained on literature","Gaia DR2","Cantat-Gaudin+2020",CG20,"VizieR AgeNN",True,"Unreliable for this metal-rich cluster (Brogaard 2021)."),
 A(3.80,None,None,"log t = 9.580 (16-84 %: 9.437-9.762)",None,"MOD50 13.13","A_V 0.654","Bayesian NN on Gaia DR3 CMD","NN (PARSEC-trained)","Gaia DR3","Hunt&Reffert2023",HR23,"VizieR logAge16/50/84",True,"Unreliable."),
 A(7.23,None,None,"log t = 9.859 +- 0.037",0.399,"4447 +- 103 pc","A_V 0.313","isochrone fit","PARSEC","Gaia DR2","Dias+2021",D21,"VizieR table12",True),
 A(4.42,None,None,"log t = 9.645",0.0,"4926 pc","-","isochrone fit (photometry not reaching TO)","-","2MASS/PPMXL","Kharchenko+2013","Kharchenko et al. 2013, A&A 558, A53","quoted by Brogaard 2021 Paper III l.384",False,"Secondary; wrong."),
 A(12.0,None,None,"12 Gyr",0.3,"mu0 12.79","0.09","isochrone","-","BVI","Stetson+2003","Stetson, Bruntt & Grundahl 2003, PASP 115, 413","Wu+14 Table table_liter",False),
 A(9.0,None,None,"9 Gyr",None,"mu0 13.0","0.15","isochrone","-","HST","King+2005","King et al. 2005, AJ 130, 626","Wu+14 Table",False),
 A(8.0,None,None,"8 Gyr (also 7.5 at [Fe/H] +0.5)",0.4,"mu0 12.96 (13.07+-0.04 RC)","0.13 (0.14+-0.04 RC)","isochrone (Y2, JHK)","Y2","JHK","Carney+2005","Carney, Lee & Dodson 2005, AJ 129, 1886","Wu+14 Table",False),
 A(8.0,1.0,None,"8.0 +- 1.0 Gyr (Padova); 8-9 (Y2)",0.39,"mu0 13.07 +- 0.05","0.09 +- 0.01","isochrone","Padova; Y2","BVI","Carraro+2006","Carraro et al. 2006, ApJ 643, 1151","Wu+14 Table",False),
 A(10.0,0.5,None,"10 +- 0.5 Gyr",0.35,"(m-M)_V 13.49-13.70","0.19-0.24","RC/isochrone","-","-","Tripicco+1995","Tripicco et al. 1995, ApJ 442, 640","Wu+14 Table",False),
 A(10.0,None,None,"10 Gyr",0.19,"(m-M)_V 12.96","0.10","isochrone","-","-","Montgomery+1994","Montgomery, Janes & Phelps 1994, AJ 108, 585","Wu+14 Table",False),
 A(7.2,None,None,"7.2 Gyr",0.3,"mu0 12.97","0.17","RC/MS","-","-","Kaluzny&Rucinski1995","Kaluzny & Rucinski 1995, A&AS 114, 1","Wu+14 Table",False),
]
rec=dict(mu0=13.09,mu0_sd=0.07,ebv=0.147,ebv_sd=0.020,dm_G_apparent=13.47,dm_G_apparent_sd=0.07,ebv_code_scale=0.145,ebv_code_scale_sd=0.022,
 corr_dmG_Ecode=0.3,mu0_code_implied=13.08,
 box_proposal="Flat grid DM_G (apparent G modulus) 13.05-13.75 (step 0.01, or 0.02 first pass) x E_code 0.05-0.30 (step 0.01). Optional real-data posterior prior: mu0_code = DM - 2.740 E ~ N(13.08, 0.07) and E_code ~ N(0.145, 0.022) [equivalently (DM_G, E_code) = (13.47 +- 0.07, 0.145 +- 0.022, rho +0.3)]; no prior for the mock recovery; add a second mock at (13.47, 0.145).",
 rationale="Isochrone-independent constraints agree (chi2 2.4/5): EB (m-M)_V 13.51 +- 0.06 (Brogaard 2011/2012), Gaia DR3 L21 parallax mu0 13.11 (13.175 with the VB21 -0.007 mas offset), Kepler asteroseismic mu0 13.09-13.11, and E(B-V) from SFD x 0.88 (0.137), Bayestar19 (0.124-0.150), spectroscopic Teff (0.160 own), Stromgren (0.155), Na D (0.153). Joint fit mu0 13.086, E_nom 0.147. Converted with L0 Gaia TO coefficients (E(BP-RP)/E 1.30, A_G 2.65; F99 1.355/2.54): DM_G 13.46-13.48, E_code 0.143-0.149. The current grid (13.23-13.50, 0.10-0.20) puts the literature DM_G 0.03 below its top edge and the mock (13.28, 0.20) on its E edge; the published real-data fit (13.333, 0.183; implied mu0 12.83, 0.25 mag too near) is reproduced by the fehm300 BC shifts at the TO (dG +0.150, dBP-RP -0.050 -> 13.33, 0.180), so a BC fix will move the fit onto the current DM top edge. The proposed box keeps the literature point >= 4 sigma from every edge and the mock and fehm300 runs interior. Differential reddening (rms ~0.01, extremes -0.03/+0.04, Brogaard 2012 map) is a broadening term, not a box term.")
bib={
 "Dufresne+2026":DUF26+" (The Absolute Age of the Open Cluster NGC 6791...)",
 "Grundahl+2008":G08,"Brogaard+2011":B11,"Brogaard+2012":B12,"Brogaard+2021a":B21a+" (Paper III, V56)","Brogaard+2021b":B21b,
 "Basu+2011":BA11,"Wu+2014":WU14,"Kallinger+2018":K18,"Miglio+2012":"Miglio et al. 2012, MNRAS 419, 2077 (not read; arXiv id not verified)",
 "McKeever+2019":MCK19,"An+2015":AN15,"An+2019":AN19,"VandenBerg+2014":VDB14,"Casagrande&VandenBerg2014":"Casagrande & VandenBerg 2014, MNRAS 444, 392 (not read)",
 "Casagrande&VandenBerg2018":"Casagrande & VandenBerg 2018, MNRAS 479, L102, arXiv:1806.01953 (code coefficients; via L0)",
 "Chaboyer+1999":C99,"Anthony-Twarog+2007":ATT07,"Kalirai+2007":"Kalirai et al. 2007, ApJ 671, 748, arXiv:0705.0977",
 "Bedin+2005":"Bedin et al. 2005, ApJL 624, L45, arXiv:astro-ph/0503397","Bedin+2008":BED08,
 "Garcia-Berro+2010":"Garcia-Berro et al. 2010, Nature 465, 194, arXiv:1005.2272","Garcia-Berro+2011":"Garcia-Berro et al. 2011, A&A 533, A31, arXiv:1107.3016",
 "Salaris+2024":"Salaris, Blouin, Cassisi & Bedin 2024, A&A, arXiv:2403.02790","Platais+2011":"Platais et al. 2011, ApJL 733, L1, arXiv:1104.5473",
 "Chi+2026":CHI26,"Ahmed2025":"Ahmed 2025, MNRAS 543, 1584, doi:10.1093/mnras/staf1469 (abstract only)",
 "Hunt&Reffert2023":HR23,"Hunt&Reffert2024":"Hunt & Reffert 2024, A&A 686, A42 (VizieR J/A+A/686/A42)","Cantat-Gaudin+2020":CG20,"Dias+2021":D21,
 "Baumgardt&Vasiliev2021":BV21,"Lindegren+2021":"Lindegren et al. 2021, A&A 649, A4 (zero point; cited, not read)",
 "Green+2019":GR19,"SFD98":"Schlegel, Finkbeiner & Davis 1998, ApJ 500, 525 (via IRSA)","SF11":"Schlafly & Finkbeiner 2011, ApJ 737, 103 (via IRSA; L0)",
 "Howell+2026":"Howell et al. 2026, arXiv:2604.27828","Frankel+2026":"Frankel, Joyce, Tayar, Rubio & Johnson 2026, arXiv:2611.25306",
 "Stetson+2003":"Stetson, Bruntt & Grundahl 2003, PASP 115, 413 (via Wu+14)","King+2005":"King et al. 2005, AJ 130, 626 (via Wu+14)",
 "Carney+2005":"Carney, Lee & Dodson 2005, AJ 129, 1886 (via Wu+14)","Carraro+2006":"Carraro et al. 2006, ApJ 643, 1151 (via Wu+14)",
 "Kharchenko+2013":"Kharchenko et al. 2013, A&A 558, A53 (via Brogaard 2021)","Tripicco+1995":"Tripicco et al. 1995, ApJ 442, 640 (via Wu+14)",
 "Montgomery+1994":"Montgomery, Janes & Phelps 1994, AJ 108, 585 (via Wu+14)","Kaluzny&Rucinski1995":"Kaluzny & Rucinski 1995, A&AS 114, 1 (via Wu+14)",
}
comp=[
 dict(feh=0.29,alpha_fe=None,method="disentangled UVES spectra of EB components + single stars (+-0.03 rand +-0.07 sys)",source=B11,where="abstract",verified_in_original=True),
 dict(feh=0.37,alpha_fe=None,method="spectroscopic literature mean (+-0.07) adopted",source=AN15,where="abstract",verified_in_original=True),
 dict(feh=0.38,alpha_fe=None,method="APOKASC DR13 [M/H] of Kepler giants (+-0.05)",source=K18,where="l.548",verified_in_original=True),
 dict(feh=0.45,alpha_fe=None,method="Stromgren hk photometric (+-0.04)",source=ATT07,where="abstract",verified_in_original=True),
 dict(feh=0.31,alpha_fe=None,method="OCCAM/APOGEE (Myers et al. 2022), +-0.04",source="Myers et al. 2022 via Frankel et al. 2026 arXiv:2611.25306",where="l.176",verified_in_original=False),
 dict(feh=0.280,alpha_fe=0.06,method="sCMD x DEB posterior ([a/Fe] prior +0.06 +- 0.08)",source=DUF26,where="l.897; l.705",verified_in_original=True),
]
diff=dict(summary="Empirical map (Brogaard 2012 Fig. 2, central ~12'): Delta E(B-V) -0.03 to +0.04, rms ~0.01; Platais 2011: ~0.05 mag g'-r' RGB colour shifts with spatial dependence; An 2019: 16 RC stars mean 0.001, sigma 0.008; Chi 2026: Gaia DR3 local correction reduces MS width only 0.0695 -> 0.0662. SFD (6.1' beam) sd 0.004 within 10', 0.015 within 30'. A broadening term (~0.013 mag rms in BP-RP), not a shift of the mean.",
 sources=[B12+" Sect. 2.2, Fig. 2",  "Platais et al. 2011, ApJL 733, L1, arXiv:1104.5473",AN19+" l.146",CHI26+" l.376-386","IRSA SFD image (this report)"])
out=dict(cluster="NGC6791",names=["NGC 6791","Berkeley 46","FSR 186","MWSC 3088","OCL 142","Theia 7859"],composition=comp,distances=dist,reddenings=red,differential_reddening=diff,ages=ages,recommended=rec,bibliography=bib)
json.dump(out,open("L9_NGC6791.json","w"),indent=1)
print("ok",len(dist),len(red),len(ages))
