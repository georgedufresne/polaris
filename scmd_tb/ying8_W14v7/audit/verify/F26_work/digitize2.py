import numpy as np
from PIL import Image
im = np.asarray(Image.open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A8_dl/ying2025_src/x/M55_chi2.png").convert("RGB")).astype(int)
r, g, b = im[..., 0], im[..., 1], im[..., 2]
dark = (r < 60) & (g < 60) & (b < 60)
# axis frame: find left/bottom spine & tick marks
colsum = dark[:, :].sum(0); rowsum = dark.sum(1)
print("strong dark cols", np.where(colsum > 500)[0], "rows", np.where(rowsum > 500)[0])
# bottom spine row
yb = np.where(rowsum > 500)[0].max(); xl = np.where(colsum > 500)[0].min()
# ticks on bottom spine: dark pixels just above spine
tk = np.where(dark[yb - 8, :])[0]; print("bottom ticks x", tk)
tl = np.where(dark[:, xl + 8])[0]; print("left ticks y", tl)
