#!/usr/bin/env python3
"""Effect of the SGBartStar values in M. Ying's define_errors.f90 on the errors his MakeTestCMD gives synthetic stars.
MakeTestCMD (Catherine/<CL>/simulateCMD/MakeTestCMD.f90, findIndxForErrors) maps a synthetic star of isochrone magnitude V
to the artificial-star (AST) magnitude bin containing V - Vsgb_iso + SGBartStar. For each cluster we read his own error
histograms (inputfiles/Verr###s.dat, Ierr###s.dat, *Boundary.dat; bin i spans (binmag(i-1), binmag(i)]) and compare the
pooled error width (half the 16-84 % range) and completeness of the bin used with his SGBartStar against the bin used
with the SGB from his own AS-test notebook.   sgbartstar_effect.py > sgbartstar_effect.txt"""
import numpy as np

C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
# cluster: (SGBartStar in define_errors.f90, SGB from his <CL>_AS_test.ipynb, note)
CASES = {
    "M55": ((-14.08, -14.14), (-13.70, -13.553), "notebook V_diff 30.98, VI_diff 0.737, V_SGB 17.28, VI_SGB 0.59"),
    "NGC5466": ((-14.173, -14.147), (-13.3733, -12.9796), "notebook V_diff 32.6533, I_diff 31.78755, V_SGB 19.28, VI_SGB 0.472"),
    "47Tuc": ((-13.01, -12.825), (-13.5542, -13.2277), "notebook V_diff 30.5742, I_diff 29.6777, V_SGB 17.02, VI_SGB 0.57"),
    "M15": ((-13.01, -12.825), (-12.998, -12.808), "notebook V_diff 31.638, VI_diff 0.728, V_SGB 18.64, VI_SGB 0.538"),
    "M30": ((-13.71, -13.327), (-13.71, -13.327), "notebook V_diff 31.70, VI_diff 0.885, V_SGB 17.99, VI_SGB 0.502"),
    "NGC4147": ((-12.891, -12.486), (-12.891, -12.486), "notebook V_diff 32.651, I_diff 31.754, V_SGB 19.76, VI_SGB 0.492"),
    "NGC5053": ((-13.213, -12.817), (-13.213, -12.817), "notebook V_diff 32.653, I_diff 31.787, V_SGB 19.44, VI_SGB 0.47"),
}


def load(cl, filt):
    d = f"{C}/{cl}/simulateCMD/inputfiles"
    rows = np.loadtxt(f"{d}/{filt}errBoundary.dat", skiprows=3)
    nrad, nmag = 10, 12
    binmag = np.unique(rows[:, 1])
    assert len(binmag) == nmag
    sig, comp, nst = np.zeros(nmag), np.zeros(nmag), np.zeros(nmag)
    for k in range(nmag):
        errs, cw, nw = [], 0.0, 0.0
        for j in range(nrad):
            iopen = k * nrad + j + 1
            e = np.loadtxt(f"{d}/{filt}err{iopen:03d}s.dat", comments="#")
            errs.append(np.atleast_1d(e))
            n = rows[k * nrad + j, 2]
            cw += rows[k * nrad + j, 3] * n
            nw += n
        e = np.concatenate(errs)
        p16, p84 = np.percentile(e, [16, 84])
        sig[k], comp[k], nst[k] = 0.5 * (p84 - p16), cw / nw, nw
    return np.sort(binmag), sig, comp, nst


def binof(binmag, m):
    """findIndxForErrors: first i with m <= binmag(i); beyond binmag(N-1) -> last bin."""
    if m > binmag[-2]:
        return len(binmag) - 1
    return int(np.argmax(m <= binmag))


for cl, (used, right, note) in CASES.items():
    print(f"== {cl}: SGBartStar used {used}, from his AS-test notebook {right} ({note})")
    print(f"   offsets used - right: V {used[0] - right[0]:+.3f}, I {used[1] - right[1]:+.3f} mag")
    for fi, filt in enumerate(("V", "I")):
        bm, sig, comp, nst = load(cl, filt)
        print(f"   {filt} bins (faint edges): " + " ".join(f"{b:.2f}" for b in bm))
        print(f"   {filt} sigma (mmag):      " + " ".join(f"{1e3 * s:5.1f}" for s in sig))
        print(f"   {filt} completeness:      " + " ".join(f"{c:5.3f}" for c in comp))
        out = []
        for dm in (-2.0, -1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 1.5, 2.0):
            iu, ir = binof(bm, used[fi] + dm), binof(bm, right[fi] + dm)
            out.append(f"{dm:+.2f}:{1e3 * sig[iu]:.1f}/{1e3 * sig[ir]:.1f}")
        print(f"   {filt} sigma used/right (mmag) at mag - SGB = " + "  ".join(out))
