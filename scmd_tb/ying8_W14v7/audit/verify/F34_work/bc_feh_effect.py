"""F34: effect of MIST [Fe/H]=-3.0 vs +0.25/+0.50 Gaia EDR3 BCs on an NGC 6791 ([Fe/H]=+0.34) isochrone,
and the age a fehm300-BC isochrone set needs to mimic an 8.3 Gyr fehp025-BC isochrone (free G and colour shifts,
i.e. free DM and E(B-V) as in the fit)."""
import sys, numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import minimize
from scipy.spatial import cKDTree
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code/isochronetoolbox")
from scmd.model import read_isochrones, select_age
from fidanka.bolometric.load import load_bol_table

D = "/dartfs-hpc/rc/home/8/f007058/.fidanka/bol/MIST/UBVRIplus/"
B = ["Gaia_G_EDR3", "Gaia_BP_EDR3", "Gaia_RP_EDR3"]
def interp(tag):
    df = list(load_bol_table(D + tag + ".UBVRIplus").values())[0].dropna(subset=B)
    return LinearNDInterpolator(df[["Teff", "logg"]].values, df[B].values)
BC = {t: interp(t) for t in ["fehm300", "fehp025", "fehp050"]}

iso = read_isochrones(sys.argv[1] if len(sys.argv) > 1 else
                      "/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10/22098/isos/isochrones_example.txt")
def cmd(age, tag):
    _, r = select_age(iso, age, exact=True)
    r = r[r["EEP"] < 605]  # MS..RGB
    bc = BC[tag](10 ** r["log_Teff"].values, r["log_g"].values)
    mb = 4.75 - 2.5 * r["log_L"].values
    G, BP, RP = (mb - bc[:, k] for k in range(3))
    ok = np.isfinite(G + BP + RP)
    return np.c_[BP[ok] - RP[ok], G[ok]], r[ok]

# 1) BC differences at fixed points (8.3 Gyr)
ref, r = cmd(8.3, "fehp025")
m3, _ = cmd(8.3, "fehm300")
d = m3 - ref
gi = ref[:, 1]
print("8.3 Gyr: fehm300 - fehp025 (dColor, dG) at absolute G:")
ito = np.argmin(ref[:, 0])  # turnoff = bluest point
for lab, i in [("MS G~6", np.argmin(abs(gi - 6))), ("MS G~5", np.argmin(abs(gi - 5))),
               ("turnoff", ito), ("SGB G~3.2", ito + np.argmin(abs(gi[ito:] - 3.2))),
               ("RGB G~1.5", ito + np.argmin(abs(gi[ito:] - 1.5))), ("RGB G~0", ito + np.argmin(abs(gi[ito:] - 0)))]:
    print(f"  {lab:10s} G={gi[i]:6.2f} BP-RP={ref[i,0]:.3f} Teff={10**r['log_Teff'].values[i]:6.0f}"
          f"  dC={d[i,0]:+.4f} dG={d[i,1]:+.4f}")
m5, _ = cmd(8.3, "fehp050")
print("  fehp050-fehp025 at turnoff dC=%+.4f dG=%+.4f" % tuple((m5 - ref)[ito]))

# 2) age mimicry: fit fehm300 isochrones of each age to the fehp025 8.3 Gyr one, MS(G<6)..RGB(G>-0.5)
def sample(c, lo=-0.5, hi=6.0, n=600):
    s = c[(c[:, 1] > lo) & (c[:, 1] < hi)]
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(s, axis=0).T))]
    t = np.linspace(0, seg[-1], n)
    return np.c_[np.interp(t, seg, s[:, 0]), np.interp(t, seg, s[:, 1])]
def dense(c, n=5000):
    seg = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
    t = np.linspace(0, seg[-1], n)
    return np.c_[np.interp(t, seg, c[:, 0]), np.interp(t, seg, c[:, 1])]
for truth_tag in ["fehp025", "fehp050"]:
    truth = sample(cmd(8.3, truth_tag)[0])
    res = []
    for age in np.round(np.arange(7.0, 9.61, 0.1), 1):
        cand = dense(cmd(age, "fehm300")[0])
        def f(p):
            tr = cKDTree(cand + p)
            return np.mean(tr.query(truth)[0] ** 2)
        o = min((minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-10)) for x0 in
                 ([0, 0], [-0.05, 0.05], [0.05, -0.05])), key=lambda o: o.fun)
        res.append((age, np.sqrt(o.fun), *o.x))
    res = pd.DataFrame(res, columns=["age", "rms", "dC", "dG"])
    b = res.loc[res.rms.idxmin()]
    # parabola through minimum
    i = int(res.rms.idxmin()); sl = res.iloc[max(i - 3, 0):i + 4]
    c2 = np.polyfit(sl.age, sl.rms ** 2, 2)
    print(f"\ntruth 8.3 Gyr {truth_tag}; best fehm300 age {b.age} (parabola {-c2[1]/(2*c2[0]):.2f}) rms {b.rms:.4f}"
          f" dC {b.dC:+.4f} dG {b.dG:+.4f}")
    print(res.round(4).to_string(index=False))
