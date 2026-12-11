"""F10 fine-grid test (production-like spacing): set 28244, ages 7.8-9.4 step 0.1, mu 13.23-13.41 step 0.02,
E 0.13-0.20 step 0.01 (production box E <= 0.20), one model seed per cell (common random numbers, as production).
Real data vs models fb 0 / 0.10 / 0.25+ridge-clean; mock truths at 8.6 Gyr, mu 13.31, E 0.18 (interior),
fb_true 0, 0.25 cleaned (2 truth seeds), 0.543 cleaned, fitted with fb=0 models."""
import sys; sys.path.insert(0, '.')
from f10lib import *
P = "/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10/28244/isos/isochrones_example.txt"
ages = [float(a) for a in sys.argv[1].split(',')]
MUS = np.round(np.arange(13.23, 13.415, 0.02), 2); ES = np.round(np.arange(0.13, 0.2005, 0.01), 2)
ren = {"G_obs": "Gmag", "BP_RP_obs": "BP_RP"}
truths = {"T0": scmd(P, 8.6, 13.31, 0.18, 0.0, 101).rename(columns=ren),
          "T25c_a": scmd(P, 8.6, 13.31, 0.18, 0.25, 101, True).rename(columns=ren),
          "T25c_b": scmd(P, 8.6, 13.31, 0.18, 0.25, 202, True).rename(columns=ren),
          "T54c": scmd(P, 8.6, 13.31, 0.18, 0.543, 101, True).rename(columns=ren)}
rows = []
for a in ages:
    for mu in MUS:
        for E in ES:
            m0 = scmd(P, a, mu, E, 0.0, 7)
            r = dict(age=a, mu=mu, E=E, real_fb0=ks(OBS, m0))
            for tn, t in truths.items(): r[f"{tn}_fb0"] = ks(t, m0)
            r["real_fb10"] = ks(OBS, scmd(P, a, mu, E, 0.10, 7))
            r["real_fb25c"] = ks(OBS, scmd(P, a, mu, E, 0.25, 7, True))
            rows.append(r)
    print(a, flush=True)
pd.DataFrame(rows).to_csv(f"fine_{sys.argv[2]}.csv", index=False)
print({k: len(v) for k, v in truths.items()})
