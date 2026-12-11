"""Digitise the null histogram in Ying 2025 Fig. M55_chi2.png (red bars) using pixel colours and axis ticks."""
import numpy as np
from PIL import Image
im = np.asarray(Image.open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_dl/ying2025_src/x/M55_chi2.png").convert("RGB")).astype(int)
H, W, _ = im.shape
r, g, b = im[..., 0], im[..., 1], im[..., 2]
red = (r > 200) & (g > 120) & (g < 175) & (b > 120) & (b < 175)
cols = np.where(red.any(0))[0]
print("image", W, H, "red cols", cols.min(), cols.max())
# per column: top-most red pixel
top = np.array([np.where(red[:, c])[0].min() if red[:, c].any() else -1 for c in range(W)])
bot = np.array([np.where(red[:, c])[0].max() if red[:, c].any() else -1 for c in range(W)])
print("bottom row of bars (y of count 0):", np.median(bot[bot > 0]))
# segments of constant top
segs = []
c = cols.min()
while c <= cols.max():
    if top[c] < 0: c += 1; continue
    s = c
    while c + 1 <= cols.max() and top[c + 1] >= 0 and abs(top[c + 1] - top[s]) <= 1: c += 1
    segs.append((s, c, top[s])); c += 1
for s in segs: print(s)
np.save("m55_null_segs.npy", np.array(segs))
