"""F10 impact test. Set 28244 (paper real-data best set), production sCMD code of scmd_ngc6791_real (noco copy),
binary step = verbatim quota_sample_stars of ~/scmd_grid_red_dist_chaboyer_g_err_3err_test_binaries_imf.py (q flat 0.5-1).
(A) real Gaia data vs models with fb = 0 / 0.10 / 0.25 / 0.25+ridge-clean / 0.54+ridge-clean.
(B) mock recovery: truths at 8.6 Gyr, mu 13.30, E 0.20 with fb_true 0, 0.25 (cleaned like the paper, |d_perp|<=0.05),
    0.54 (cleaned), 0.25 (not cleaned); fitted with binary-free models (the production setting). 2 seeds per model cell,
    2 truth seeds."""
import sys, pickle, glob; sys.path.insert(0, '.')
from f10lib import *
import f10lib; _iso = f10lib._iso
P = "/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10/28244/isos/isochrones_example.txt"
for f in glob.glob("isocache_*.pkl"):
    for k, v in pickle.load(open(f, "rb")).items(): _iso[(P,) + k] = v
ages = [float(a) for a in sys.argv[1].split(',')]
MUS = [13.22, 13.26, 13.30, 13.34, 13.38]; ES = [0.16, 0.18, 0.20, 0.22, 0.24]
truths = {}
for ts in (101, 202):
    for name, fb, cl in [("T0", 0.0, False), ("T25c", 0.25, True), ("T54c", 0.543, True), ("T25u", 0.25, False)]:
        truths[f"{name}_s{ts}"] = scmd(P, 8.6, 13.30, 0.20, fb, ts, cl).rename(columns={"G_obs": "Gmag", "BP_RP_obs": "BP_RP"})
rows = []
for a in ages:
    for mu in MUS:
        for E in ES:
            for s in (1, 2):
                m0 = scmd(P, a, mu, E, 0.0, s)
                r = dict(age=a, mu=mu, E=E, seed=s, n_model=len(m0), real_fb0=ks(OBS, m0))
                for tn, t in truths.items(): r[f"{tn}_fb0"] = ks(t, m0)
                for vn, fb, cl in [("fb10", 0.10, False), ("fb25", 0.25, False), ("fb25c", 0.25, True), ("fb54c", 0.543, True)]:
                    r[f"real_{vn}"] = ks(OBS, scmd(P, a, mu, E, fb, s, cl))
                rows.append(r)
    print(a, flush=True)
pd.DataFrame(rows).to_csv(f"exp_{sys.argv[2]}.csv", index=False)
print({k: len(v) for k, v in truths.items()})
