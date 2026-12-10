"""A6: F606W-F814W and M606 change at fixed isochrone points when the MIST ACS/WFC BC table is taken at a different
[Fe/H] node (production node = nearest to the cluster [Fe/H]; alternative = nearest to [M/H] ~ [Fe/H] + 0.75[a/Fe]
(Salaris), and +-1 node for the run-to-run [Fe/H] spread). Reuses bc_node_test.py's table reader. Read-only."""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bc_node_test import bc_interp, COLS
from trunc_weight import w_block
F = "/dartfs-hpc/scratch/f007058"
cases = [  # label, kind, path, age, production node, alternatives
    ("M15 DSEP4 run 10000", "mist", f"{F}/M15/iso_dsep4mc/10000/isos/isochrones_example.txt", 13.5, "fehm225", ["fehm200", "fehm250"]),
    ("47Tuc DSEP4 run 10000", "mist", f"{F}/scmd_tb/tuc_iso_d4v2_mcfix/10000/isos/isochrones_example.txt", 12.0, "fehm075", ["fehm050", "fehm100"]),
    ("NGC4147 W run 10000", "w", f"{F}/emul_W14/gc_v7/iso_ngc4147w1000/10000/isos/isochrones_example.txt", 13.0, "fehm175", ["fehm150", "fehm200"]),
    ("NGC6362 W run 10000", "w", f"{F}/emul_W14/gc_v7/iso_ngc6362w1000/10000/isos/isochrones_example.txt", 12.5, "fehm100", ["fehm075", "fehm125"]),
    ("M55 W run 20000", "w", f"{F}/emul_W14/gc_v7/iso_m55w1000/20000/isos/isochrones_example.txt", 13.0, "fehm200", ["fehm175", "fehm225"]),
]
for lab, kind, path, age, node, alts in cases:
    if kind == "w":
        d = w_block(path, age)
        b = pd.DataFrame({"initial_mass": d[:, 1], "log_L": d[:, 2], "log_Teff": d[:, 3], "log_g": d[:, 4]})
    else:
        df = pd.read_csv(path, sep=r"\s+", comment="#", header=None, names=COLS, usecols=[1, 2, 7, 10, 12])
        a = np.unique(df.isochrone_age_yr); a0 = a[np.argmin(abs(a - age * 1e9))]
        b = df[df.isochrone_age_yr == a0]
    b = b.sort_values("initial_mass")
    b = b[b.log_L < 2.0]
    def phot(tag):
        bc = bc_interp(tag)(10 ** b.log_Teff.values, b.log_g.values)
        mb = 4.75 - 2.5 * b.log_L.values
        return mb - bc[:, 0], (mb - bc[:, 0]) - (mb - bc[:, 1])
    v0, c0 = phot(node)
    ito = int(np.nanargmin(np.where(v0 < np.nanmax(v0) - 0.5, c0, np.inf)))
    ms = np.arange(ito); post = np.arange(ito, len(v0))
    P = {"MS(TO+2)": ms[np.nanargmin(abs(v0[ms] - (v0[ito] + 2)))], "MS(TO+1)": ms[np.nanargmin(abs(v0[ms] - (v0[ito] + 1)))],
         "TO": ito, "SGB(+0.10)": post[np.nanargmin(abs(c0[post] - (c0[ito] + 0.10)))]}
    P["RGB(SGB-1.5)"] = post[np.nanargmin(abs(v0[post] - (v0[P["SGB(+0.10)"]] - 1.5)))]
    print(f"{lab}, {age} Gyr, production {node}: " + ", ".join(f"{k} M606 {v0[i]:.2f} VI {c0[i]:.3f}" for k, i in P.items()))
    for t in alts:
        v, c = phot(t)
        rel = [1000 * ((c[i] - c[P['TO']]) - (c0[i] - c0[P['TO']])) for i in P.values()]
        print(f"   {t} - {node}: dVI " + ", ".join(f"{k} {1000*(c[i]-c0[i]):+.1f}" for k, i in P.items()) +
              " mmag; relative to TO: " + ", ".join(f"{k} {r:+.1f}" for k, r in zip(P, rel)) +
              f"; dM606 TO {1000*(v[P['TO']]-v0[P['TO']]):+.1f}, SGB-TO {1000*((v[P['SGB(+0.10)']]-v[P['TO']])-(v0[P['SGB(+0.10)']]-v0[P['TO']])):+.1f}")
