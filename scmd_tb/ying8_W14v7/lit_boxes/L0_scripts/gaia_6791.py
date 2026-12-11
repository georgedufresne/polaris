"""NGC 6791 Gaia coefficients: own synphot ([Fe/H] +0.3 by linear interpolation between ATLAS9 p02 and p05), CV18 fit,
Babusiaux 2018 (DR2, FM07, A0 = 3.1 E), Gaia EDR3 law (F19, solar; ESA auxiliary csv read as numbers)."""
import sys, csv
import numpy as np, pandas as pd
DLX = sys.argv[1]
d = pd.read_pickle("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L0_scripts/grid_ext.pkl")
def at(T, lg, law, rv=3.1, e=0.10, cols=("g2", "bp2", "rp2", "ebprp2", "g3", "bp3", "rp3", "ebprp3", "ebv_own")):
    r = {}
    for g in ("p02k2", "p05k2"):
        s = d[(d.grid == g) & (d.teff == T) & np.isclose(d.logg, lg) & (d.law == law) & np.isclose(d.rv, rv) & np.isclose(d.ebv_nom, e)]
        r[g] = s.iloc[0]
    w = (0.3 - 0.2) / 0.3
    return {c: (1 - w) * r["p02k2"][c] + w * r["p05k2"][c] for c in cols}
print("(1) own synphot, [Fe/H] +0.3, per NOMINAL E(B-V) [per own E(B-V)], E_nom 0.15; DR2 revised (energy) | EDR3 (photon)")
for law in ("CCM89", "O94", "F99"):
    for rv in (2.9, 3.1, 3.3) if law == "F99" else (3.1,):
        for T, lg in ((5500, 4.0), (5750, 4.0), (6000, 4.0), (5750, 3.5), (4750, 2.5)):
            x = at(T, lg, law, rv, 0.15)
            o = x["ebv_own"]
            print(f" {law:5s} RV {rv} {T} {lg}: DR2 G {x['g2']:.3f} BP {x['bp2']:.3f} RP {x['rp2']:.3f} E(BP-RP) {x['ebprp2']:.3f} "
                  f"[own: G {x['g2']/o:.3f} E(BP-RP) {x['ebprp2']/o:.3f}] | EDR3 G {x['g3']:.3f} BP {x['bp3']:.3f} RP {x['rp3']:.3f} "
                  f"E(BP-RP) {x['ebprp3']:.3f} | E_own/E {o:.3f}")
print("\n non-linearity, F99 RV 3.1 5750 K logg 4.0 [Fe/H] +0.3, DR2: E_nom, A_G/E, E(BP-RP)/E")
for e in (0.05, 0.10, 0.15, 0.20, 0.30):
    x = at(5750, 4.0, "F99", 3.1, e); print(f"  {e:.2f} {x['g2']:.3f} {x['bp2']:.3f} {x['rp2']:.3f} {x['ebprp2']:.3f}")
C18 = {"G": (1.4013, 3.1406, -1.5626, -0.0101), "BP": (1.7895, 4.2355, -2.7071, -0.0253), "RP": (1.8593, 0.3985, -0.1771, 0.0026)}
print("\n(2) CV18 fit at [Fe/H] +0.3 (slight extrapolation): per nominal E")
for T in (5500, 5600, 5750, 5800, 6000):
    v = [C18[f][0] + T/1e4*(C18[f][1] + C18[f][2]*T/1e4) + C18[f][3]*0.3 for f in ("G", "BP", "RP")]
    print(f"  {T}: G {v[0]:.3f} BP {v[1]:.3f} RP {v[2]:.3f} E(BP-RP) {v[1]-v[2]:.3f}")
print("\n(3) Babusiaux+2018 (DR2, FM07, A0 = 3.1 E(B-V)), per E(B-V): (BP-RP)_0 0.75-0.95 (NGC 6791 TO ~0.8-0.9), E 0.15")
B18 = {"G": (0.9761, -0.1704, 0.0086, 0.0011, -0.0438, 0.0013, 0.0099), "BP": (1.1517, -0.0871, -0.0333, 0.0173, -0.0230, 0.0006, 0.0043),
       "RP": (0.6104, -0.0170, -0.0026, -0.0017, -0.0078, 0.00005, 0.0006)}
for c0 in (0.75, 0.80, 0.85, 0.90, 0.95, 1.20):
    A0 = 3.1 * 0.15
    k = {b: (lambda c: c[0] + c[1]*c0 + c[2]*c0**2 + c[3]*c0**3 + c[4]*A0 + c[5]*A0**2 + c[6]*c0*A0)(B18[b]) for b in B18}
    print(f"  C0 {c0}: A_G/E {3.1*k['G']:.3f} A_BP/E {3.1*k['BP']:.3f} A_RP/E {3.1*k['RP']:.3f} E(BP-RP)/E {3.1*(k['BP']-k['RP']):.3f}")
print("\n(4) Gaia EDR3 law (F19, solar metallicity), TeffNorm = Teff/5040 and BPRP fits, A0 = 3.1 x 0.15; MainSequence | HRDTop")
def load(fn):
    rows = list(csv.DictReader(open(fn)))
    return {(r["Xname"], r["Kname"]): [float(r[k]) for k in ("Intercept", "X", "X2", "X3", "A", "A2", "A3", "XA", "AX2", "XA2")] for r in rows}
MS = load(DLX + "/Fitz19_EDR3_MainSequence.csv"); TOP = load(DLX + "/Fitz19_EDR3_HRDTop.csv")
def kf(c, X, A): return c[0] + c[1]*X + c[2]*X**2 + c[3]*X**3 + c[4]*A + c[5]*A**2 + c[6]*A**3 + c[7]*A*X + c[8]*A*X**2 + c[9]*X*A**2
A0 = 3.1 * 0.15
for T in (5500, 5750, 6000):
    X = T / 5040.
    out = []
    for tab in (MS, TOP):
        g, bp, rp = (kf(tab[("TeffNorm", f"k{b}")], X, A0) * 3.1 for b in ("G", "BP", "RP"))
        out.append(f"G {g:.3f} BP {bp:.3f} RP {rp:.3f} E(BP-RP) {bp-rp:.3f}")
    print(f"  Teff {T}: MS {out[0]} | Top {out[1]}")
for c0 in (0.80, 0.85, 0.90):
    g, bp, rp = (kf(MS[("BPRP", f"k{b}")], c0, A0) * 3.1 for b in ("G", "BP", "RP"))
    print(f"  (BP-RP)0 {c0}: MS G {g:.3f} BP {bp:.3f} RP {rp:.3f} E(BP-RP) {bp-rp:.3f}")
