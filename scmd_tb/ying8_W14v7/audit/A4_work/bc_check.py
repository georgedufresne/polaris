import numpy as np, glob, os, sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from scipy.interpolate import LinearNDInterpolator
SRC = "/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF"
def load(tag):
    cols=None; rows=[]
    for line in open(f"{SRC}/{tag}.HST_ACSWF"):
        if line.startswith("#"):
            if "Teff" in line and "logg" in line: cols=line[1:].split()
            continue
        if line.strip(): rows.append([float(x) for x in line.split()])
    d=np.array(rows); k=(d[:,cols.index("Av")]==0)&(d[:,cols.index("Rv")]==3.1)
    return LinearNDInterpolator(d[k][:,[cols.index("Teff"),cols.index("logg")]], d[k][:,[cols.index("ACS_WFC_F606W"),cols.index("ACS_WFC_F814W")]])
pts = {"lowMS 5200/4.7": (5200, 4.7), "MS 5900/4.55": (5900, 4.55), "TO 6450/4.15": (6450, 4.15), "SGB 6000/3.7": (6000, 3.7), "lowRGB 5300/3.2": (5300, 3.2), "RGB 4900/2.4": (4900, 2.4)}
tags = sorted([os.path.basename(f).split(".")[0] for f in glob.glob(f"{SRC}/feh*.HST_ACSWF")])
T = {t: load(t) for t in tags if t in ("fehm250","fehm225","fehm200","fehm175","fehm150","fehm125","fehm100","fehm075","fehm050")}
print("BC(F606W)-BC(F814W) = -(colour offset); table of colour (F606W-F814W) contribution -[BC606-BC814] and BC606")
print(f"{'point':18s}" + "".join(f"{t:>16s}" for t in T))
for n,(te,lg) in pts.items():
    row=[]
    for t,f in T.items():
        b=np.asarray(f(te,lg)).ravel(); row.append(f"{-(b[0]-b[1]):+.4f}/{-b[0]:+.4f}")
    print(f"{n:18s}" + "".join(f"{r:>16s}" for r in row))
