"""Step 3a: empirical test of the V,I -> ACS F606W-F814W step with no Teff and no isochrone fit.
Same stars: ACS GC Treasury photometry (Anderson et al. 2008 catalogues, inputs/acs/<dir>/final/REAL/<NGC>R.RDVIQ.cal.adj.zpt,
F606W and F814W VEGAmag) cross-matched with Stetson's ground-based standard-field photometry (CADC/CANFAR
STETSON/Standards/<NGC>/<NGC>.pos/.pho; downloaded to dl/stetson, untrusted data: run python with -I).
For each matched star: r_X = (F606W-F814W)_ACS - X(V-I)_Stetson, X = the V-I -> ACS mapping of
  S     = Sirianni (2005) synthetic polynomial (what Ying's code applies to V&C V-I),
  MIST  = MIST's own synthetic V-I and ACS along a metal-poor isochrone path (Teff, log g of Ying's M15 13 Gyr isochrone,
          MIST tables at the cluster [Fe/H]), separately for the dwarf/TO branch and the SGB/RGB branch,
  MARCS = the same with CV14 MARCS ([a/Fe] +0.4).
Phases from the ACS CMD with the prep.json turnoff (inputs/<CL>/prep.json): TO = within 0.4 mag of the MSTO in F606W and bluer than
MSTO + 0.06; MS = fainter than MSTO + 0.6; RGB = brighter than SGB - 0.6 and redder than MSTO + 0.2 (HB stars excluded by colour).
Reddening: both colours dereddened with E(B-V) (Harris 2010) x 1.25 for V-I (Dean et al. 1978) and x 0.984 for F606W-F814W
(Sirianni 2005 G2 star); the differential RGB-TO statistic is insensitive to this to < 1 mmag.
Output: s3_acs_vs_stetson.txt / .csv (per cluster x phase medians, bootstrap errors, RGB - TO differences)."""
import sys, json
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from bclib import Mist, Marcs, sirianni_synth as S

Y8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
ST = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/dl/stetson"
OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval"
# cluster: (acs dir, NGC, [Fe/H] (Harris 2010), E(B-V) (Harris 2010), prep.json dir or None, MSTO F606W, MSTO colour)
CL = {"M30": ("NGC7099.M30", "NGC7099", -2.27, 0.03, "M30"),
      "M15": ("NGC7078.M15", "NGC7078", -2.37, 0.10, None),
      "NGC5053": ("NGC5053", "NGC5053", -2.27, 0.01, "NGC5053"),
      "NGC5466": ("NGC5466", "NGC5466", -1.98, 0.00, "NGC5466"),
      "M55": ("NGC6809.M55", "NGC6809", -1.94, 0.08, "M55"),
      "NGC4147": ("NGC4147", "NGC4147", -1.80, 0.02, "NGC4147"),
      "NGC6362": ("NGC6362", "NGC6362", -0.99, 0.09, "NGC6362")}
M15_TO = (19.05, 0.488, 18.64)   # Ying's M15 MSTO F606W, colour, SGB F606W (inputs/prep_cluster.py docstring)


def read_acs(d, ngc):
    f = f"{Y8}/inputs/acs/{d}/final/REAL/{ngc}R.RDVIQ.cal.adj.zpt"
    names = open(f).readline().split()
    names = [n if n != "err" else ("err", "err_VI", "err_I")[k] for k, n in
             zip([names[:i].count("err") for i in range(len(names))], names)]
    a = pd.read_csv(f, sep=r"\s+", skiprows=3, names=names, usecols=["Vvega", "err", "VIvega", "Ivega", "Vground",
                                                                      "Iground", "wV", "wI", "qfitV", "qfitI", "RA", "Dec"])
    return a


def read_stetson(ngc):
    pos = pd.read_csv(f"{ST}/{ngc}.pos", sep=r"\s+", header=None, usecols=[0, 1, 12], names=["ra", "dec", "id"], dtype={12: str})
    rows = []
    for line in open(f"{ST}/{ngc}.pho").read().splitlines()[1:]:
        w = line.split()
        if len(w) < 22:
            continue
        rows.append(dict(id=w[0], V=float(w[9]), sV=float(w[10]), NV=int(w[11]), I=float(w[17]), sI=float(w[18]),
                         NI=int(w[19]), vary=float(w[21])))
    pho = pd.DataFrame(rows)
    return pos.merge(pho, on="id")


def tangent(ra, dec, ra0, dec0):
    return (ra - ra0) * np.cos(np.radians(dec0)) * 3600, (dec - dec0) * 3600


def match(a, s):
    ra0, dec0 = np.median(a.RA), np.median(a.Dec)
    ax, ay = tangent(a.RA.values, a.Dec.values, ra0, dec0)
    sx, sy = tangent(s.ra.values, s.dec.values, ra0, dec0)
    bright = a.Vvega.values < 19.5
    tb = cKDTree(np.column_stack([ax[bright], ay[bright]]))
    dx, dy = 0.0, 0.0
    for rad in (3.0, 1.0, 0.3):                       # iterate a global offset
        d, i = tb.query(np.column_stack([sx + dx, sy + dy]), distance_upper_bound=rad)
        ok = np.isfinite(d)
        if ok.sum() < 5:
            break
        j = np.flatnonzero(bright)[i[ok]]
        dx += np.median(ax[j] - (sx[ok] + dx)); dy += np.median(ay[j] - (sy[ok] + dy))
    tall = cKDTree(np.column_stack([ax, ay]))
    d, i = tall.query(np.column_stack([sx + dx, sy + dy]), distance_upper_bound=0.15)
    ok = np.isfinite(d)
    # isolation: no other ACS star within 1.5" brighter than (this star's F606W + 2.5) - ground-based blends
    iso = np.zeros(len(s), bool)
    for k in np.flatnonzero(ok):
        nb = tall.query_ball_point([ax[i[k]], ay[i[k]]], 1.5)
        nb = [n for n in nb if n != i[k]]
        iso[k] = not np.any(a.Vvega.values[nb] < a.Vvega.values[i[k]] + 2.5)
    m = s[ok].copy()
    m["acs_i"] = i[ok]; m["iso"] = iso[ok]; m["sep"] = d[ok]
    for c in ("Vvega", "VIvega", "Ivega", "Vground", "Iground", "wV", "wI", "qfitV", "qfitI", "err"):
        m[c] = a[c].values[i[ok]]
    return m, (dx, dy)


def isochrone_path():
    f = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M15/outiso/feh227.10000"
    blocks, cur, age = {}, [], None
    for line in open(f):
        if line.startswith("#NPTS"):
            continue
        if line.startswith("#") and not line.startswith("#EEP"):
            age = float(line.split()[3]); blocks[age] = cur = []
            continue
        if line.startswith("#EEP") or not line.strip():
            continue
        w = line.replace("*", " ").split()
        cur.append([float(w[2]), float(w[3])])
    p = np.array(blocks[13000.0])
    g, tl = p[:, 0], p[:, 1]
    ito = np.argmax(tl)
    return dict(dwarf=(10 ** tl[:ito + 1], g[:ito + 1]), giant=(10 ** tl[ito:], g[ito:]))


def mapping(fun, branch):
    T, g = branch
    vi, acs = fun(T, g, "vi"), fun(T, g, "acs")
    o = np.argsort(vi)
    return vi[o], acs[o]


def main():
    path = isochrone_path()
    mist, marcs = Mist(), Marcs("p04")
    res, allstars = [], []
    for cl, (d, ngc, feh, ebv, prep) in CL.items():
        a = read_acs(d, ngc); s = read_stetson(ngc)
        m, off = match(a, s)
        if prep:
            p = json.load(open(f"{Y8}/inputs/{prep}/prep.json")); to_v, to_c, sgb_v = p["msto_v"], p["msto_vi"], p["sgb_v"]
        else:
            to_v, to_c, sgb_v = M15_TO
        good = (m.iso & (m.sV < 0.02) & (m.sI < 0.02) & (m.NV >= 4) & (m.NI >= 4) & (m.V < 50) & (m.I < 50)
                & (m.err < 0.02) & (m.qfitV < 0.1) & (m.qfitI < 0.1) & (m.Vvega > 13.0) & (np.abs(m.vary) < 1.5))
        g = m[good].copy()
        g["vi0"] = (g.V - g.I) - 1.25 * ebv
        g["acs0"] = g.VIvega - 0.984 * ebv
        ph = np.full(len(g), "", object)
        ph[(np.abs(g.Vvega - to_v) < 0.4) & (g.VIvega < to_c + 0.06)] = "TO"
        ph[(g.Vvega > to_v + 0.6)] = "MS"
        ph[(g.Vvega < sgb_v - 0.6) & (g.VIvega > to_c + 0.2)] = "RGB"
        g["phase"] = ph
        g = g[g.phase != ""]
        fm = lambda T, gg, w: mist(T, gg, feh, w)
        fc = lambda T, gg, w: marcs(T, gg, max(feh, -2.5), w)
        pred = {}
        for name, f in (("MIST", fm), ("MARCS", fc)):
            dv, da = mapping(f, path["dwarf"]); gv, ga = mapping(f, path["giant"])
            pred[name] = np.where(g.phase == "RGB", np.interp(g.vi0, gv, ga), np.interp(g.vi0, dv, da))
        g["r_S"] = g.acs0 - S(g.vi0)
        g["r_MIST"] = g.acs0 - pred["MIST"]
        g["r_MARCS"] = g.acs0 - pred["MARCS"]
        g["cl"] = cl
        allstars.append(g)
        rng = np.random.default_rng(1)
        line = dict(cl=cl, feh=feh, ebv=ebv, n_match=len(m), n_good=int(good.sum()), off_x=off[0], off_y=off[1])
        for phs in ("TO", "MS", "RGB"):
            x = g[g.phase == phs]
            line[f"n_{phs}"] = len(x)
            line[f"vi_{phs}"] = np.median(x.vi0) if len(x) else np.nan
            for r in ("r_S", "r_MIST", "r_MARCS"):
                if len(x) >= 3:
                    v = x[r].values
                    bs = [np.median(rng.choice(v, len(v))) for _ in range(2000)]
                    line[f"{r}_{phs}"] = np.median(v); line[f"{r}_{phs}_e"] = np.std(bs)
                else:
                    line[f"{r}_{phs}"] = np.nan; line[f"{r}_{phs}_e"] = np.nan
        for r in ("r_S", "r_MIST", "r_MARCS"):
            line[f"{r}_RGBmTO"] = line[f"{r}_RGB"] - line[f"{r}_TO"]
            line[f"{r}_RGBmTO_e"] = np.hypot(line[f"{r}_RGB_e"], line[f"{r}_TO_e"])
        res.append(line)
        print(cl, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in line.items()}, flush=True)
    r = pd.DataFrame(res)
    st = pd.concat(allstars)
    r.to_csv(f"{OUT}/s3_acs_vs_stetson.csv", index=False, float_format="%.4f")
    st.to_csv(f"{OUT}/s3_acs_vs_stetson_stars.csv", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
