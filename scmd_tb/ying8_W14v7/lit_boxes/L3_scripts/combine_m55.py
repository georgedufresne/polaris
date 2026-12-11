"""Combine isochrone-independent mu0 and E(B-V) estimates for M55 (values transcribed from L3_M55.md, sources there)."""
import numpy as np
def wmean(lab, vals):
    v = np.array([x[1] for x in vals]); s = np.array([x[2] for x in vals]); w = 1 / s**2
    m = np.sum(w * v) / w.sum(); e = w.sum() ** -0.5; chi2 = np.sum(w * (v - m) ** 2); dof = len(v) - 1
    print(f"\n{lab}: N={len(v)}  weighted mean {m:.3f} +- {e:.3f}  chi2/dof {chi2:.2f}/{dof}  -> scaled err {e*max(1,np.sqrt(chi2/dof)):.3f}")
    print(f"   unweighted mean {v.mean():.3f}, median {np.median(v):.3f}, sd {v.std(ddof=1):.3f}, range {v.min():.3f}-{v.max():.3f}")
    for n, x, sx in vals: print(f"   {n:48s} {x:.3f} +- {sx:.3f}  pull {(x-m)/sx:+.2f}")
    return m, e
# mu0, isochrone-independent (geometric or empirically calibrated); sigma = stat (+) sys
mu = [
 ("Gaia EDR3 parallax VB21 0.209 -0.007 (BV21) / 0.209 / CR24 0.211; mean 13.45", 13.45, 0.11),
 ("Gaia EDR3 kinematic (BV21)", 13.58, 0.10),
 ("EB V54 Kaluzny+14 (0.05 stat + 0.07 Teff scale)", 13.58, np.hypot(0.05, 0.07)),
 ("Subdwarf MS fit, Gaia EDR3 (BV21; eps_SD 0.077)", 13.58, 0.08),
 ("Subdwarf MS fit, Gaia DR2 (VdB&D18; at E 0.115, +-0.04 for dE 0.01)", 13.54, 0.08),
 ("HB alignment + omega Cen DEB (Cerny+20)", 13.53, np.hypot(0.04, 0.10)),
]
m, e = wmean("mu0 (isochrone-independent)", mu)
m2, e2 = wmean("mu0 without the Gaia parallax", [x for x in mu if not x[0].startswith("Gaia EDR3 parallax")])
m3, e3 = wmean("mu0 without the two subdwarf fits correlated in E (keep BV21 one)", [x for x in mu if "VdB&D18" not in x[0]])
# cross-checks (not used): model-based
print("\nmodel-based cross-checks: VdB&D18 HB/RR (13.93-3.1*0.12)=%.3f, VdB24 ZAHB (13.95-3.1*0.12)=%.3f, Gontcharov23 13.60, Gontcharov26 13.62, Valcin20 13.70, Valcin25 13.635, WK17 %.3f, Dotter10 ~13.70, BV21 lit 13.650, BV21 mean 13.641" % (13.93 - 0.372, 13.95 - 0.372, 14.068 - 0.392))
# E(B-V), isochrone-independent, on a 'true'/Johnson-like scale
eb = [
 ("SF11 recalibrated SFD (0.86 x 0.1359 ACS field); +-0.012 calib", 0.117, 0.012),
 ("Alves+14 2MASS NIR (A_V 0.30, A_V/A_K 8.9); +-0.015 law/zero point", 0.097, 0.015),
 ("Olech+99 RRab minimum light", 0.11, 0.03),
 ("Richter+99 Stromgren giants", 0.11, 0.02),
 ("Cerny+20 relative colour alignment", 0.12, 0.02),
]
mE, eE = wmean("E(B-V) (isochrone-independent)", eb)
mod = np.array([0.107, 0.12, 0.118, 0.130, 0.1225, 0.120, 0.09, 0.117, 0.126, 0.094])
print("\nmodel-based E(B-V) (Dotter10 0.113/1.06, Siegel11, Gontch23, Gontch26, VdBD18 0.120-0.125, VdB24 adopted, Valcin20, Valcin25, WK17 A_V/3.1, Ying25 0.10/1.06): mean %.3f sd %.3f" % (mod.mean(), mod.std(ddof=1)))
# recommendation and conversion (L0: A606 = 2.84 E, E68 = 1.06 E; R = 2.68)
MU0, SMU0, EBV, SEBV = 13.56, 0.06, 0.113, 0.012
A606, SA, K68, SK = 2.84, 0.12, 1.06, 0.04
mu606 = MU0 + A606 * EBV; E68 = K68 * EBV
s606 = np.sqrt(SMU0**2 + (A606 * SEBV)**2 + (SA * EBV)**2); s68 = np.sqrt((K68 * SEBV)**2 + (SK * EBV)**2)
print(f"\nrecommended mu0 {MU0} +- {SMU0}, E(B-V) {EBV} +- {SEBV} -> mu606 {mu606:.3f} +- {s606:.3f}, E68 {E68:.3f} +- {s68:.3f}")
print(f"  (audit conversion A606 2.885, E68 1.025: mu606 {MU0+2.885*EBV:.3f}, E68 {1.025*EBV:.3f})")
print(f"  3-sigma box: mu606 {mu606-3*s606:.2f}-{mu606+3*s606:.2f}, E68 {max(0,E68-3*s68):.3f}-{E68+3*s68:.3f}")
print(f"  2-sigma box: mu606 {mu606-2*s606:.2f}-{mu606+2*s606:.2f}, E68 {max(0,E68-2*s68):.3f}-{E68+2*s68:.3f}")
for lab, mu_, e_ in [("our W posterior centre", 13.850, 0.088), ("Ying T7", 14.03, 0.10), ("our grid bottom corner", 13.80, 0.08), ("Ying wide-box best", 13.918, 0.088)]:
    print(f"  {lab}: mu606 {mu_}, E68 {e_} -> implied mu0 (R 2.68) {mu_-2.68*e_:.3f}; E(B-V) {e_/1.06:.3f}; mu606 offset from rec {mu_-mu606:+.3f} ({(mu_-mu606)/s606:+.1f} sd), E68 offset {e_-E68:+.3f} ({(e_-E68)/s68:+.1f} sd)")
