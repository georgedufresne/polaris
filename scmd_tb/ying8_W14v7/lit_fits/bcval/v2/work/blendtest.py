"""BCVAL2: blend diagnostic. Residual (ACS - MIST prediction) vs predicted blend colour shift dCu (unresolved ACS
neighbours, Gaussian FWHM 1.5"), per region, pooled over clusters (cluster-mean removed per region)."""
import glob, os, sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np, pandas as pd, rstats
X = sys.argv[1] if len(sys.argv) > 1 else "dCx"
rows = []
for f in sorted(glob.glob(f"{rstats.STARS}/*.json")):
    n = os.path.basename(f)[:-5]
    d, m = rstats.load(n)
    s = rstats.select(d, fx=1.0, dcx=0.2)
    s = s[s.region.isin(["TO", "MS1", "RGB1", "RGB2"])].copy()
    s["r"] = s.C - s.p_mist; s["ngc"] = n
    rows.append(s)
x = pd.concat(rows)
for reg in ["TO", "MS1", "RGB1", "RGB2"]:
    y = x[x.region == reg].copy()
    # remove the per-cluster median of the clean stars to compare clusters together
    ref = y[y[X].abs() < 0.002].groupby("ngc").r.median()
    y = y[y.ngc.isin(ref.index)]
    y["rr"] = y.r - y.ngc.map(ref)
    k = rstats.clipmask(y.rr.values, 4)
    y = y[k]
    bins = [-0.05, -0.01, -0.005, -0.002, 0.002, 0.005, 0.01, 0.02, 0.05]
    g = y.groupby(pd.cut(y[X], bins), observed=False).rr.agg(["count", "mean", "median"])
    p = np.polyfit(y[X][(y[X].abs() < 0.05)], y.rr[(y[X].abs() < 0.05)], 1)
    print(reg, "n", len(y), "slope d(resid)/d(dCu) = %.2f" % p[0])
    print(g.round(4).to_string())
    # mean dCu of the baseline-selected stars (|dCu|<0.005, fVu,fIu<0.03)
    b = y[(y[X].abs() < 0.005) & (y.fVx < 0.03) & (y.fIx < 0.03)]
    print("  baseline sample mean dCu = %.5f (n %d)" % (b[X].mean(), len(b)))
