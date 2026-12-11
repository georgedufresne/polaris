"""Median (bias) and 16-84% half width of his AST (input-output) errors per magnitude bin, pooled over radial bins weighted
by star count, for the bin a star at (mag - SGB) falls in with SGBartStar used vs right (findIndxForErrors logic)."""
import numpy as np
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
CASES = {"M55": ((-14.08, -14.14), (-13.70, -13.553)), "NGC5466": ((-14.173, -14.147), (-13.3733, -12.9796)),
         "47Tuc": ((-13.01, -12.825), (-13.5542, -13.2277))}
def load(cl, f):
    d = f"{C}/{cl}/simulateCMD/inputfiles"; rows = np.loadtxt(f"{d}/{f}errBoundary.dat", skiprows=3)
    bm = rows[::10, 1]; out = []
    for k in range(12):
        e = np.concatenate([np.atleast_1d(np.loadtxt(f"{d}/{f}err{k*10+j+1:03d}s.dat", comments="#")) for j in range(10)])
        out.append(e)
    return bm, out
def binof(bm, m):
    return len(bm) - 1 if m > bm[-2] else int(np.argmax(m <= bm))
for cl, (used, right) in CASES.items():
    print("==", cl)
    E = {f: load(cl, f) for f in "VI"}
    for dm in (-1.5, -0.75, -0.25, 0.0, 0.5, 1.0, 1.5):
        s = []
        for lab, anc in (("used", used), ("right", right)):
            bv = binof(E["V"][0], anc[0] + dm); bi = binof(E["I"][0], anc[1] + dm)
            ev, ei = E["V"][1][bv], E["I"][1][bi]
            hw = lambda e: 0.5 * np.subtract(*np.percentile(e, [84, 16]))
            # colour error: independent draws -> width sqrt(hv^2+hi^2), bias = med(V) - med(I)
            s.append(f"{lab}: bins V{bv+1}/I{bi+1} medV {1e3*np.median(ev):+5.1f} medI {1e3*np.median(ei):+5.1f} "
                     f"col bias {1e3*(np.median(ev)-np.median(ei)):+5.1f} col hw {1e3*np.hypot(hw(ev),hw(ei)):4.1f}")
        print(f" mag-SGB {dm:+.2f} | " + " | ".join(s))
