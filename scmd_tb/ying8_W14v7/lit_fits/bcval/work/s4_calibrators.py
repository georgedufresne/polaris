"""Step 4: V-I - Teff calibrators with Teff not from isochrone fitting.
(A) Empirical IRFM colour-Teff-[Fe/H] relations, inverted to V-I at given Teff:
    C10   Casagrande et al. 2010 Table 4 (dl/papers/1001.3142.txt:1029): dwarfs/subgiants, V-I 0.46-1.47, sigma 59 K
    GHB09 Gonzalez Hernandez & Bonifacio 2009 Table 5 (0901.3034.txt:1075): dwarfs, V-I 0.5-1.4, [Fe/H] -3.1..0.3, sigma 52 K
    RM05d / RM05g Ramirez & Melendez 2005 Tables 2-5 (astro-ph_0503110.txt:246, 272, 324-326, 398-401): dwarfs / giants,
          theta = eq. (1), Teff = 5040/theta + P(X) per [Fe/H] bin; sigma 68 K (dwarfs), 40 K (giants)
    RM05T RM05 Table 8 (astro-ph_0503110.txt:691-735): tabulated intrinsic V-I (dwarfs, giants) at [Fe/H] 0, -1, -2, -3.
(B) Isochrone points: Teff, log g of Ying's M15 theoretical isochrones (Catherine/M15/outiso/feh227.<run>, 3 runs x 12, 13,
    14 Gyr): TO = hottest point; RGB(M606 2.5), RGB(M606 1.5) located with his F606W column (located only; colours are
    recomputed); the relations are evaluated at these Teff with [Fe/H] = -2.3 (and -1.0 via the same Teff/log g, for scale).
(C) Model V-I at the same points: MIST (UBVRIplus), V&C (FEHA = [Fe/H] + 0.2), MARCS (CV14 a+0.4).
Output: s4_calibrators.txt / .csv."""
import sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np, pandas as pd
from scipy.optimize import brentq
from bclib import Mist, VC, Marcs, sirianni_synth as S

C10 = (0.4033, 0.8171, -0.1987, -0.0409, 0.0319, 0.0012, (0.46, 1.47))
GHB = (0.4025, 0.8324, -0.2041, -0.0555, 0.0410, -0.0003, (0.5, 1.4))
RMD = (0.3295, 0.9516, -0.2290, -0.0316, 0.0003, -0.0081)
RMG = (0.3575, 0.9069, -0.2025, 0.0395, -0.0551, -0.0061)
RMD_P = {-1.0: ([-22.9008, 40.2078], (0.597, 1.052)), -2.0: ([-667.732, 1709.88, -1069.62], (0.547, 1.026))}
RMG_P = {-1.0: ([-0.14180], (0.795, 1.524)), -2.0: ([9.31011], (0.870, 1.303)), -3.0: ([-23.0514], (0.812, 1.095))}


def theta(c, X, F):
    return c[0] + c[1] * X + c[2] * X ** 2 + c[3] * X * F + c[4] * F + c[5] * F ** 2


def vi_simple(c, T, F):
    f = lambda X: 5040 / theta(c, X, F) - T
    X = brentq(f, 0.2, 2.5)
    lo, hi = c[6] if len(c) > 6 else (0, 9)
    return X, (lo <= X <= hi)


def rm_bin(F):
    return -1.0 if -1.5 < F <= -0.5 else (-2.0 if -2.5 < F <= -1.5 else -3.0)


def vi_rm(c, Ptab, T, F, binF=None):
    b = binF if binF is not None else rm_bin(F)
    if b not in Ptab:
        return np.nan, False
    P, (lo, hi) = Ptab[b]
    f = lambda X: 5040 / theta(c, X, F) + np.polyval(P[::-1], X) - T
    X = brentq(f, 0.2, 2.5)
    return X, (lo <= X <= hi)


RM05T = {  # Table 8 V-I: (dwarf/giant, [Fe/H]) -> {Teff: V-I}
    ("d", -1.0): {4750: 0.980, 5000: 0.882, 5250: 0.800, 5500: 0.731, 5750: 0.670, 6000: 0.616},
    ("d", -2.0): {4750: 0.958, 5000: 0.876, 5250: 0.801, 5500: 0.735, 5750: 0.674, 6000: 0.619, 6250: 0.571},
    ("g", -1.0): {4250: 1.281, 4500: 1.110, 4750: 0.977, 5000: 0.870},
    ("g", -2.0): {4500: 1.135, 4750: 0.987},
    ("g", -3.0): {4750: 1.006, 5000: 0.877}}


def iso_points(run, ages=(12000.0, 13000.0, 14000.0)):
    f = f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.{run}"
    blocks, cur = {}, None
    for line in open(f):
        if line.startswith("#NPTS") or line.startswith("#EEP") or not line.strip():
            continue
        if line.startswith("#"):
            cur = blocks.setdefault(float(line.split()[3]), []); continue
        w = line.replace("*", " ").split()
        cur.append([float(w[2]), float(w[3]), float(w[10])])   # log g, log Teff, F606W (his)
    out = []
    for a in ages:
        p = np.array(blocks[a]); g, tl, m6 = p.T
        ito = np.argmax(tl)
        rg = slice(ito, None)
        def at(m):
            gi, ti, mi = g[rg], tl[rg], m6[rg]
            k = np.flatnonzero((mi[:-1] - m) * (mi[1:] - m) <= 0)
            k = k[ti[k] < tl[ito] - 0.04][0]     # on the RGB proper (past the SGB)
            w = (m - mi[k]) / (mi[k + 1] - mi[k])
            return 10 ** (ti[k] + w * (ti[k + 1] - ti[k])), gi[k] + w * (gi[k + 1] - gi[k])
        T25, g25 = at(2.5); T15, g15 = at(1.5)
        out.append(dict(run=run, age=a / 1000, T_TO=10 ** tl[ito], g_TO=g[ito], T_R25=T25, g_R25=g25, T_R15=T15, g_R15=g15))
    return out


def main():
    pts = pd.DataFrame([r for run in (10000, 10010, 10027) for r in iso_points(run)])
    mist, marcs = Mist(), Marcs("p04")
    rows = []
    for F in (-2.3, -1.0):
        vc = VC(round(F + 0.2, 2))
        for _, p in pts.iterrows():
            r = dict(feh=F, run=p.run, age=p.age, T_TO=p.T_TO, g_TO=p.g_TO, T_R25=p.T_R25, g_R25=p.g_R25)
            for lab, T, g in (("TO", p.T_TO, p.g_TO), ("R25", p.T_R25, p.g_R25), ("R15", p.T_R15, p.g_R15)):
                r[f"MIST_{lab}"] = mist(T, g, F, "vi")[0]; r[f"VC_{lab}"] = vc(T, g, "vi")[0]; r[f"MARCS_{lab}"] = marcs(T, g, F, "vi")[0]
                r[f"MISTacs_{lab}"] = mist(T, g, F)[0]; r[f"VCacs_{lab}"] = vc(T, g)[0]; r[f"MARCSacs_{lab}"] = marcs(T, g, F)[0]
            r["C10_TO"], r["C10_TO_ok"] = vi_simple(C10, p.T_TO, F)
            r["GHB_TO"], r["GHB_TO_ok"] = vi_simple(GHB, p.T_TO, F)
            r["RMd_TO"], r["RMd_TO_ok"] = vi_rm(RMD, RMD_P, p.T_TO, F)
            for lab, T in (("R25", p.T_R25), ("R15", p.T_R15)):
                r[f"RMg_{lab}"], r[f"RMg_{lab}_ok"] = vi_rm(RMG, RMG_P, T, F)
                r[f"RMg3_{lab}"], r[f"RMg3_{lab}_ok"] = vi_rm(RMG, RMG_P, T, F, -3.0 if F < -1.5 else -1.0)
            rows.append(r)
    d = pd.DataFrame(rows)
    d.to_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/s4_calibrators.csv", index=False, float_format="%.4f")
    pd.set_option("display.width", 250)
    for F in (-2.3, -1.0):
        x = d[d.feh == F]
        print(f"\n[Fe/H] {F}: isochrone points (Ying M15 runs 10000/10010/10027, 12-14 Gyr): T_TO {x.T_TO.min():.0f}-{x.T_TO.max():.0f} "
              f"(log g {x.g_TO.mean():.2f}), T_RGB(M606 2.5) {x.T_R25.min():.0f}-{x.T_R25.max():.0f} (log g {x.g_R25.mean():.2f})")
        print("  V-I at TO   : MIST %.3f VC %.3f MARCS %.3f | C10 %.3f (in range %s) GHB09 %.3f (%s) RM05d %.3f (%s)" % (
            x.MIST_TO.mean(), x.VC_TO.mean(), x.MARCS_TO.mean(), x.C10_TO.mean(), x.C10_TO_ok.all(), x.GHB_TO.mean(),
            x.GHB_TO_ok.all(), x.RMd_TO.mean(), x.RMd_TO_ok.all()))
        print("  V-I at RGB25: MIST %.3f VC %.3f MARCS %.3f | RM05g %.3f (in range %s) RM05g(-3/-1 bin) %.3f (%s)" % (
            x.MIST_R25.mean(), x.VC_R25.mean(), x.MARCS_R25.mean(), x.RMg_R25.mean(), x.RMg_R25_ok.all(), x.RMg3_R25.mean(), x.RMg3_R25_ok.all()))
        print("  RGB25 - TO in V-I: MIST %.3f VC %.3f MARCS %.3f" % ((x.MIST_R25 - x.MIST_TO).mean(), (x.VC_R25 - x.VC_TO).mean(), (x.MARCS_R25 - x.MARCS_TO).mean()))
        for g in ("RMg", "RMg3"):
            for dw in ("C10", "GHB", "RMd"):
                e = (x[f"{g}_R25"] - x[f"{dw}_TO"])
                # convert to ACS with Sirianni-free local slope: use MIST's own d(acs)/d(vi) along the isochrone
                print(f"    calib {g}-{dw}: RGB25-TO V-I = {e.mean():.3f} (per-point sd {e.std():.3f});  minus MIST {(e - (x.MIST_R25 - x.MIST_TO)).mean():+.3f},"
                      f" minus VC {(e - (x.VC_R25 - x.VC_TO)).mean():+.3f}, minus MARCS {(e - (x.MARCS_R25 - x.MARCS_TO)).mean():+.3f}")
        print("  RGB25 - TO in ACS: MIST %.4f VC+S %.4f MARCS %.4f" % ((x.MISTacs_R25 - x.MISTacs_TO).mean(), (x.VCacs_R25 - x.VCacs_TO).mean(),
                                                                  (x.MARCSacs_R25 - x.MARCSacs_TO).mean()))


if __name__ == "__main__":
    main()
