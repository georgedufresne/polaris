import sys; sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np, tlib
h = tlib.harris(); print({k: h[k] for k in ["NGC7099", "NGC6809", "NGC4147", "NGC6341", "NGC104"]})
pm, pc, pg, br = tlib.iso_path(); i = np.argmin(abs(pm)); print("iso TO logg", pg[np.argmin(pc)], "path pts", len(pm))
for dm in [1.0, 0.0, -0.5, -1.0, -2.0, -3.0]:
    print("dm", dm, "logg RGB", tlib.assign_logg(np.array([dm]), np.array([0.15 if dm < -0.3 else 0.0]))[0])
for feh in [-2.3, -1.5, -0.7]:
    for lt, g in [(np.log10(6400), 4.1), (np.log10(5050), 2.9)]:
        vi, a = tlib.mist_colours(np.array([lt]), np.array([g]), feh, 0.0)
        vm, am = tlib.marcs_colours(np.array([lt]), np.array([g]), feh, 0.0)
        print(f"feh {feh} T {10**lt:.0f} g {g}: MIST V-I {vi[0]:.4f} ACS {a[0]:.4f} | MARCS V-I {vm[0]:.4f} ACS {am[0]:.4f} | Sir syn(MISTvi) {tlib.sirianni0(vi,'syn')[0]:.4f} obs {tlib.sirianni0(vi,'obs')[0]:.4f}")
# predicted with reddening
vi = np.array([0.55, 0.95]); g = np.array([4.1, 2.9])
for f in ["mist", "marcs"]:
    print(f, getattr(tlib, "pred_" + f)(vi, g, -2.3, 0.03))
print("sir", tlib.pred_sirianni(vi, g, -2.3, 0.03), tlib.pred_sirianni(vi, g, -2.3, 0.03, "obs"))
print("mist redd", tlib.mist_reddening(vi, g, -2.3, 0.1))
