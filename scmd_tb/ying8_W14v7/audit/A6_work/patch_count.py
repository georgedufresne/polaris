"""A6: DSEP4 pyeep isochrones patched from tracks (patch_lower_ms.py writes EEP 0 rows): how many patched points lie in
the KS window (abs F606W window from the fit's mu), and the largest M606 step there, for the weighted runs."""
import sys, numpy as np, pandas as pd, json
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable, ISO_COLUMNS
S = "/dartfs-hpc/scratch/f007058/scmd_tb"
for lab, fit, post, mu in [("47Tuc D4", "tuc_final_mc_refined", "posterior_strict_D17", 13.39), ("M15 D4", "m15_final_mc_refined", "posterior_strict_yingbox", 15.48)]:
    st = json.load(open(f"{S}/{fit}/setup.json")); bc = BCTable(st["bc"]); (c0, c1), (w0, w1) = st["ks_window"]
    W = pd.read_csv(f"{S}/{fit}/{post}/posterior_weights.csv", usecols=["simulation_id", "age_gyr", "P_KS_normalized"])
    g = W.groupby(["simulation_id", "age_gyr"]).P_KS_normalized.sum(); g /= g.sum()
    runs = W.groupby("simulation_id").P_KS_normalized.sum().sort_values(ascending=False).index[:8]
    wp = 0.0; out = []
    for r in runs:
        df = pd.read_csv(st["iso"].format(run=r), sep=r"\s+", comment="#", header=None, names=ISO_COLUMNS, usecols=[0, 1, 2, 7, 10, 12])
        ages = g.loc[r].index
        for a in ages:
            b = df[np.isclose(df.isochrone_age_yr, a * 1e9, rtol=1e-6)].sort_values("initial_mass")
            m = bc.absolute(b); v = m["F606W"]
            k = (v >= w0 - mu) & (v <= w1 - mu)
            np0 = int(np.sum(b.EEP.values[k] == 0))
            dv = np.max(np.abs(np.diff(v[k]))) if k.sum() > 1 else np.nan
            if np0: wp += g.loc[(r, a)]
            out.append((r, a, int(k.sum()), np0, dv))
    O = pd.DataFrame(out, columns=["run", "age", "npts_window", "n_patched", "max_dM606"])
    print(f"{lab}: top-8 runs ({len(O)} weighted ages): weight on cells with patched points in the window {wp:.3f}; "
          f"patched pts in window median {O.n_patched.median():.0f} max {O.n_patched.max()}; max M606 step in window median {O.max_dM606.median():.3f} max {O.max_dM606.max():.3f}")
    print(O.groupby("run").agg(n=("age", "size"), npw=("npts_window", "median"), patched=("n_patched", "max"), step=("max_dM606", "max")).to_string())
