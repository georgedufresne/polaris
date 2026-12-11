"""Digitise Ying 2025 M55_chi2.png null histogram: x 0.010->px105, 0.020->px747; count 0->py757, 50 per 93.3 px."""
import numpy as np
from PIL import Image
im = np.asarray(Image.open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_dl/ying2025_src/x/M55_chi2.png").convert("RGB")).astype(int)
r, g, b = im[..., 0], im[..., 1], im[..., 2]
red = (r > 200) & (g > 110) & (g < 185) & (b > 110) & (b < 185)
green = (g > 100) & (r < 80) & (b < 80)
X = lambda px: 0.010 + (px - 105) / 642 * 0.010
C = lambda py: (757 - py) / 93.375 * 50
tops = {}
for c in range(106, 747):
    rr = np.where(red[11:757, c] | green[11:757, c])[0]
    # ignore lone green line pixels above bars: require red within 6 px below
    rr2 = [y for y in rr if red[11 + y: 11 + y + 8, c].any()]
    if rr2: tops[c] = 11 + min(rr2)
# group into bars by vertical edges (white gap lines between bars are absent; use jumps in top)
cs = sorted(tops); vals = np.array([tops[c] for c in cs]); cs = np.array(cs)
edges = [0] + [i for i in range(1, len(cs)) if abs(vals[i] - vals[i - 1]) > 2 or cs[i] - cs[i-1] > 1] + [len(cs)]
bars = []
for a, bnd in zip(edges[:-1], edges[1:]):
    if bnd - a < 6: continue
    bars.append((X(cs[a]), X(cs[bnd - 1] + 1), C(np.median(vals[a:bnd]))))
for x0, x1, n in bars: print(f"{x0:.5f}-{x1:.5f} {n:6.1f}")
B = np.array(bars); np.savetxt("m55_null_hist_digitised.txt", B, header="ks_lo ks_hi count (digitised from Ying 2025 M55_chi2.png)")
n = B[:, 2]; mid = (B[:, 0] + B[:, 1]) / 2
m = np.sum(n * mid) / n.sum(); s = np.sqrt(np.sum(n * (mid - m) ** 2) / n.sum())
cdf = np.cumsum(n) / n.sum()
print(f"total {n.sum():.0f}; mean {m:.5f} sd {s:.5f}; mean+3sd {m+3*s:.5f}; 95% {mid[np.searchsorted(cdf,0.95)]:.5f} 99% {mid[np.searchsorted(cdf,0.99)]:.5f}")
