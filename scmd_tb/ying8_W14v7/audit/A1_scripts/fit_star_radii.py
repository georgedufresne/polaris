"""A1 audit: radial distribution of the observed 2D-KS fit stars (setup 'obs') of every GC fit, relative to
Harris (2010) core and half-light radii and to Milone+12 R_min.  Centre = ast.centre() of the raw catalogue (as the fit code does);
fit stars approximated by raw stars with F606W in SGB +/- 2 within ridge_width of the fiducial (ACS/WFC 0.05"/px).  Read-only."""
import json, sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.ast import centre
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter
B = "/dartfs-hpc/scratch/f007058/scmd_tb/"
fits = {"M15": ("m15_final_mc_refined", "NGC 7078", 0.83), "47Tuc": ("tuc_final_mc_refined", "NGC 104", 0.83),
        "M30": ("ying8_W14v7/fits/M30_refined", "NGC 7099", 0.0), "M55": ("ying8_W14v7/fits/M55_refined", "NGC 6809", 0.0),
        "NGC4147": ("ying8_W14v7/fits/NGC4147_refined", "NGC 4147", 0.0), "NGC5053": ("ying8_W14v7/fits/NGC5053_refined", "NGC 5053", 0.0),
        "NGC5466": ("ying8_W14v7/fits/NGC5466_refined", "NGC 5466", 0.0), "NGC6362": ("ying8_W14v7/fits/NGC6362_refined", "NGC 6362", 0.0)}
# Harris 2010 r_c, r_h (arcmin), parsed from A1_dl_harris/mwgc.dat part III
harris = {}
for l in open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A1_dl_harris/mwgc.dat", encoding="latin-1"):
    for key in ["NGC 7078", "NGC 104 ", "NGC 7099", "NGC 6809", "NGC 4147", "NGC 5053", "NGC 5466", "NGC 6362"]:
        if l.startswith(" " + key) or l.startswith(key):
            harris.setdefault(key.strip(), []).append(l.rstrip())
rows = []
for cl, (fd, ngc, rmin) in fits.items():
    s = json.load(open(B + fd + "/setup.json"))
    raw = pd.read_csv(s["obs_raw"], sep=r"\s+", usecols=["x", "y", "Vvega", "VIvega"])
    fl = pd.read_csv(s["fiducial"]).sort_values("v")
    lo, hi = s["sgb_v"] - s["window_dmag"], s["sgb_v"] + s["window_dmag"]
    near = np.abs(raw.VIvega - np.interp(raw.Vvega, fl.v, fl.vi)) < s["ridge_width"]
    o = raw[(raw.Vvega >= lo) & (raw.Vvega <= hi) & near].rename(columns={"Vvega": "v", "VIvega": "vi"})
    xc, yc = centre(raw.x.values, raw.y.values)
    r = np.hypot(o.x - xc, o.y - yc) * 0.05 / 60.0    # arcmin
    rows.append(dict(cluster=cl, n=len(o), xc=xc, yc=yc, r_med=np.median(r), r_p10=np.percentile(r, 10),
                     r_p90=np.percentile(r, 90), r_max=r.max(), f_lt_rmin=(r < rmin).mean() if rmin else 0.0, rmin=rmin))
print(pd.DataFrame(rows).to_string(index=False, float_format=lambda v: f"{v:.3f}"))
for k, v in harris.items():
    print(k); [print("   ", x) for x in v]
