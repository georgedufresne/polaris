"""A6 audit: effect of the BC-table [Fe/H] node on F606W-F814W along isochrones (read-only on inputs).
For an isochrone block, compute M606 and V-I with MIST ACS/WFC BCs at several [Fe/H] nodes (built in memory with
the same recipe as ying8_W14v7/inputs/bc/make_bc.py) and report colour differences at fixed points: lower MS
(M606 = TO+2), turnoff (bluest point), SGB (TO-0.5 mag... midpoint), lower RGB (M606 = SGB-1.5)."""
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import LinearNDInterpolator

SRC = "/dartfs-hpc/scratch/f007058/mist_bc/HST_ACSWF"
COLS = ["EEP", "isochrone_age_yr", "initial_mass", "star_mass", "star_mdot", "he_core_mass", "c_core_mass", "log_L",
        "log_LH", "log_LHe", "log_Teff", "log_R", "log_g", "surface_h1", "surface_he3", "surface_he4", "surface_c12",
        "surface_o16", "log_center_T", "log_center_Rho", "center_gamma", "center_h1", "center_he4", "center_c12"]
_cache = {}


def bc_interp(tag):
    if tag in _cache:
        return _cache[tag]
    cols, rows = None, []
    for line in open(f"{SRC}/{tag}.HST_ACSWF"):
        if line.startswith("#"):
            if "Teff" in line and "logg" in line:
                cols = line[1:].split()
            continue
        if line.strip():
            rows.append([float(x) for x in line.split()])
    d = np.array(rows)
    k = (d[:, cols.index("Av")] == 0.0) & (d[:, cols.index("Rv")] == 3.1)
    f = LinearNDInterpolator(d[k][:, [cols.index("Teff"), cols.index("logg")]],
                             d[k][:, [cols.index("ACS_WFC_F606W"), cols.index("ACS_WFC_F814W")]])
    _cache[tag] = f
    return f


def read_block(path, age_gyr):
    df = pd.read_csv(path, sep=r"\s+", comment="#", header=None, names=COLS)
    ages = np.unique(df.isochrone_age_yr)
    a = ages[np.argmin(abs(ages - age_gyr * 1e9))]
    return df[df.isochrone_age_yr == a].sort_values("EEP" if False else "initial_mass")


def phot(blk, tag):
    bc = bc_interp(tag)(10 ** blk.log_Teff.values, blk.log_g.values)
    mbol = 4.75 - 2.5 * blk.log_L.values
    v, i = mbol - bc[:, 0], mbol - bc[:, 1]
    return v, v - i


def points(v, c):
    # monotone pieces: TO = bluest point among upper MS; SGB = point where colour = TO colour + 0.05 redwards above TO;
    ito = np.nanargmin(np.where(v < np.nanmax(v) - 0.5, c, np.inf))
    vto = v[ito]
    ms = np.arange(ito)                     # masses below TO
    ims = ms[np.nanargmin(abs(v[ms] - (vto + 2.0)))]
    post = np.arange(ito, len(v))
    isgb = post[np.nanargmin(abs(c[post] - (c[ito] + 0.10)))]
    irgb = post[np.nanargmin(abs(v[post] - (v[isgb] - 1.5)))]
    return dict(MS2=ims, TO=ito, SGB=isgb, RGB15=irgb)


if __name__ == "__main__":
    path, age = sys.argv[1], float(sys.argv[2])
    tags = sys.argv[3:]
    blk = read_block(path, age)
    ref = None
    out = {}
    for t in tags:
        v, c = phot(blk, t)
        out[t] = (v, c)
    v0, c0 = out[tags[0]]
    p = points(v0, c0)
    print(f"{path} age {age} Gyr; points from {tags[0]}: " + ", ".join(f"{k}: M606={v0[i]:.3f} VI={c0[i]:.4f} logTe={blk.log_Teff.values[i]:.4f} logg={blk.log_g.values[i]:.2f}" for k, i in p.items()))
    for t in tags[1:]:
        v, c = out[t]
        print(f"  {t} - {tags[0]}: " + ", ".join(f"{k}: dVI={1000*(c[i]-c0[i]):+.1f} mmag dM606={1000*(v[i]-v0[i]):+.1f}" for k, i in p.items()))
