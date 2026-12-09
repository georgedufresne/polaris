"""Do the AST (input - output) magnitudes carry a systematic offset (e.g. the short/long-exposure scale offset of
transform.data, 0.026-0.027 mag) that the 'nearest' model would copy into the sCMDs?  Median (input - output) of
recovered ASTs per magnitude bin and by output exposure flag; and the real stars' calibrated - instrumental offset
per magnitude bin and flag."""
import sys
import numpy as np
import pandas as pd
ACS = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/acs"
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
CL = {"M15": ("NGC7078.M15", "NGC7078", 31.6176, 30.8912, 18.64, 17.5, 16.65),
      "47Tuc": ("NGC0104.47T", "NGC0104", 30.5911, 29.7079, 17.02, 16.48, 15.55),
      "M30": ("NGC7099.M30", "NGC7099", 31.7105, 30.8259, 18.00, 17.60, 16.66),
      "M55": ("NGC6809.M55", "NGC6809", 30.9626, 30.2245, 17.29, 16.86, 16.08),
      "NGC4147": ("NGC4147", "NGC4147", 32.6706, 31.7851, 19.77, 18.49, 17.61),
      "NGC5053": ("NGC5053", "NGC5053", 32.6734, 31.8202, 19.45, 18.53, 17.61),
      "NGC5466": ("NGC5466", "NGC5466", 32.673, 31.8198, 19.28, 18.44, 17.63),
      "NGC6362": ("NGC6362", "NGC6362", 31.6287, 30.9003, 18.24, 17.33, 16.70)}
only = sys.argv[1:] or list(CL)
for cl in only:
    d, n, zv, zi, sgb, slv, sli = CL[cl]
    a = f"{ACS}/{d}/final/ARTS"
    inp = np.loadtxt(f"{a}/ARTSTAR.LIST", comments="#", usecols=(0, 1, 2, 3))
    out = np.loadtxt(f"{a}/{n}A.XYVIQ", usecols=(0, 1, 2, 3, 16, 17))
    inp = inp[:len(out)]
    rec = (np.hypot(inp[:, 0] - out[:, 0], inp[:, 1] - out[:, 1]) < 0.5) & (np.abs(inp[:, 2] - out[:, 2]) < 0.75) & (np.abs(inp[:, 3] - out[:, 3]) < 0.75)
    V = inp[:, 2] + zv
    ev, ei = inp[:, 2] - out[:, 2], inp[:, 3] - out[:, 3]
    wv, wi = out[:, 4].astype(int), out[:, 5].astype(int)
    print(f"== {cl}: window F606W {sgb - 3:.2f}-{sgb + 3:.2f} (with pad), short/long V {slv}, I {sli}")
    print("  V bin | n rec | median dV (in-out) | median dI | median d(V-I) | share long(V) | median dV long / short")
    for lo in np.arange(sgb - 3.0, sgb + 3.0, 0.5):
        m = rec & (V >= lo) & (V < lo + 0.5)
        if m.sum() < 30:
            continue
        ml, ms = m & (wv == 1), m & (wv == 2)
        sl = f"{np.median(ev[ml]):+.4f}" if ml.sum() > 20 else "   -   "
        ss = f"{np.median(ev[ms]):+.4f}" if ms.sum() > 20 else "   -   "
        print(f"  {lo:5.2f}-{lo + 0.5:5.2f} | {m.sum():5d} | {np.median(ev[m]):+.4f} | {np.median(ei[m]):+.4f} | {np.median(ev[m] - ei[m]):+.4f} | {np.mean(wv[m] == 1):.2f} | {sl} / {ss}")
    # real stars: calibrated - instrumental per bin and flag
    raw = pd.read_csv(f"{ACS}/{d}/final/REAL/{n}R.RDVIQ.cal.adj.zpt", sep=r"\s+", usecols=["Vvega", "Ivega", "wV", "wI"])
    xy = np.loadtxt(f"{ACS}/{d}/final/REAL/{n}R.XYVIQ", usecols=(2, 3))
    dzv, dzi = raw.Vvega.values - xy[:, 0], raw.Ivega.values - xy[:, 1]
    print("  real stars: V bin | n | median cal-inst V (long / short) | I (long / short)")
    for lo in np.arange(sgb - 3.0, sgb + 3.0, 0.5):
        m = (raw.Vvega.values >= lo) & (raw.Vvega.values < lo + 0.5) & (xy[:, 0] < 0) & (xy[:, 1] < 0)
        if m.sum() < 30:
            continue
        f = lambda x, w, k: f"{np.median(x[m & (w == k)]):.4f}" if (m & (w == k)).sum() > 10 else "   -   "
        print(f"  {lo:5.2f}-{lo + 0.5:5.2f} | {m.sum():5d} | {f(dzv, raw.wV.values, 1)} / {f(dzv, raw.wV.values, 2)} | {f(dzi, raw.wI.values, 1)} / {f(dzi, raw.wI.values, 2)}")
