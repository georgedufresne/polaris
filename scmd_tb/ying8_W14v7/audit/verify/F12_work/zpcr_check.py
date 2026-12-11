# Compare Ying's ZPCR fit-star photometry with the raw ACS catalogue (match by x,y): is a colour offset applied?
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
base = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs"
for cl in sys.argv[1:]:
    y = pd.read_csv(f"{base}/{cl}/ying_{cl}_fitstars_2dKS_ZPCR.dat")
    r = pd.read_csv(f"{base}/{cl}/{cl}.dat", sep=r"\s+", skiprows=3, header=None, usecols=[1, 2, 3, 5, 7])
    r.columns = ["x", "y", "V", "VI", "I"]
    t = cKDTree(r[["x", "y"]].values)
    d, k = t.query(y[["x", "y"]].values)
    m = d < 0.05
    rr = r.iloc[k[m]].reset_index(drop=True); yy = y[m].reset_index(drop=True)
    print(f"{cl}: {m.sum()}/{len(y)} matched; median dV {np.median(yy.v-rr.V):+.4f} dI {np.median(yy.i-rr.I):+.4f} "
          f"d(v-i) {np.median((yy.v-yy.i)-(rr.V-rr.I)):+.4f} d(vi col) {np.median(yy.vi-(rr.V-rr.I)):+.4f} "
          f"p5/p95 dvi {np.percentile(yy.vi-(rr.V-rr.I),5):+.4f}/{np.percentile(yy.vi-(rr.V-rr.I),95):+.4f}; vi-(v-i) median {np.median(yy.vi-(yy.v-yy.i)):+.4f}")
