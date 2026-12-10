"""Short/long exposure boundary: (1) is there a colour step between stars measured in the short (flag 2) and the long
(flag 1) exposures at the same F606W, in the zp-corrected fit stars (offset from the observed ridge)?  (2) do the ASTs
show the same mix of regimes at the same magnitude (share of long-exposure measurements, real vs AST)?  (3) the error
size per regime (robust colour width of real stars vs AST colour error)."""
import numpy as np
import pandas as pd
from A7_common import setup, fit_stars, robust_sigma

ACS = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/acs"
D = {"M15": ("NGC7078.M15", "NGC7078"), "47Tuc": ("NGC0104.47T", "NGC0104"), "M30": ("NGC7099.M30", "NGC7099"),
     "M55": ("NGC6809.M55", "NGC6809"), "NGC4147": ("NGC4147", "NGC4147"), "NGC5053": ("NGC5053", "NGC5053"),
     "NGC5466": ("NGC5466", "NGC5466"), "NGC6362": ("NGC6362", "NGC6362")}
for cl, (d, n) in D.items():
    s = setup(cl)
    raw, keep, rc = fit_stars(s)
    w = pd.read_csv(s.obs_raw, sep=r"\s+", usecols=["wV", "wI"])
    wv, wi = w.wV.values[:len(raw)], w.wI.values[:len(raw)]
    o = np.argsort(rc.ridge.mag)
    off = raw.vi.values - np.interp(raw.v.values, rc.ridge.mag[o], rc.ridge.color[o])
    print(f"== {cl}: short/long V {s.short_long_v}, I {s.short_long_i} (F606W of the I boundary ~ I + colour)")
    print("  F606W bin | n long-V / short-V | colour offset long-V / short-V (median) | step | width long / short")
    for a in np.arange(s.short_long_v - 0.6, s.short_long_v + 0.6, 0.2):
        m = keep & (raw.v.values > a) & (raw.v.values < a + 0.2)
        ml, ms = m & (wv == 1), m & (wv == 2)
        if ml.sum() < 5 or ms.sum() < 5:
            print(f"  {a:.2f}-{a + 0.2:.2f} | {ml.sum():4d} / {ms.sum():4d}")
            continue
        print(f"  {a:.2f}-{a + 0.2:.2f} | {ml.sum():4d} / {ms.sum():4d} | {np.median(off[ml]):+.4f} / {np.median(off[ms]):+.4f} | "
              f"{np.median(off[ms]) - np.median(off[ml]):+.4f} | {robust_sigma(off[ml]):.4f} / {robust_sigma(off[ms]):.4f}")
    # pooled over the transition: all bins where both regimes have >= 5 stars
    m = keep & (np.abs(raw.v.values - s.short_long_v) < 0.4)
    ml, ms = m & (wv == 1), m & (wv == 2)
    if ml.sum() > 5 and ms.sum() > 5:
        # magnitude-matched: subtract each bin's median of all stars first
        b = np.digitize(raw.v.values, np.arange(s.short_long_v - 0.4, s.short_long_v + 0.41, 0.1))
        offc = off.copy()
        for k in np.unique(b[m]):
            mk = m & (b == k)
            offc[mk] -= np.median(off[mk])
        dd = np.median(offc[ms]) - np.median(offc[ml])
        se = 1.2533 * np.hypot(robust_sigma(offc[ms]) / np.sqrt(ms.sum()), robust_sigma(offc[ml]) / np.sqrt(ml.sum()))
        print(f"  pooled +-0.4 mag, bin-centred: short-V minus long-V colour {dd:+.4f} +- {se:.4f} (n {ms.sum()} / {ml.sum()})")
    # I boundary
    m = keep & (np.abs(raw.i.values - s.short_long_i) < 0.4)
    ml, ms = m & (wi == 1), m & (wi == 2)
    if ml.sum() > 5 and ms.sum() > 5:
        b = np.digitize(raw.i.values, np.arange(s.short_long_i - 0.4, s.short_long_i + 0.41, 0.1))
        offc = off.copy()
        for k in np.unique(b[m]):
            mk = m & (b == k)
            offc[mk] -= np.median(off[mk])
        dd = np.median(offc[ms]) - np.median(offc[ml])
        se = 1.2533 * np.hypot(robust_sigma(offc[ms]) / np.sqrt(ms.sum()), robust_sigma(offc[ml]) / np.sqrt(ml.sum()))
        print(f"  I boundary +-0.4 mag, bin-centred: short-I minus long-I colour {dd:+.4f} +- {se:.4f} (n {ms.sum()} / {ml.sum()})")
    # AST regime share vs real share
    a = f"{ACS}/{d}/final/ARTS"
    inp = np.loadtxt(f"{a}/ARTSTAR.LIST", comments="#", usecols=(2,))
    out = np.loadtxt(f"{a}/{n}A.XYVIQ", usecols=(2, 16))
    inp = inp[:len(out)]
    V = inp + s.zp_v
    rec = np.abs(inp - out[:, 0]) < 0.75
    line = []
    for a0 in np.arange(s.short_long_v - 0.4, s.short_long_v + 0.41, 0.2):
        mr = (raw.v.values > a0) & (raw.v.values < a0 + 0.2) & np.isin(wv, (1, 2))
        ma = rec & (V > a0) & (V < a0 + 0.2)
        line.append(f"{a0:.1f}: {np.mean(wv[mr] == 1):.2f}/{np.mean(out[ma, 1] == 1):.2f}")
    print("  long-V share real/AST by F606W:", "; ".join(line))
