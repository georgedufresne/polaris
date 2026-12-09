"""NGC 6791: the 'observed' CMD of every NGC 6791 leg (referee mock chaboyer_..._001) vs the real cleaned Gaia catalogue."""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.stats import ks_2d, rank2d
H = "/dartfs-hpc/rc/home/8/f007058"
mock = pd.read_csv(f"{H}/NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv")
real = pd.read_csv(f"{H}/cleaned_ngc6791_no_blue_stragglers.csv")
W = ((0.9, 1.7), (16.25, 18.0))
def win(d):
    c, m = d.BP_RP.values, d.Gmag.values
    k = (c >= W[0][0]) & (c <= W[0][1]) & (m >= W[1][0]) & (m <= W[1][1])
    return np.column_stack([c[k], m[k]])
pm, pr = win(mock), win(real)
print(f"mock: {len(mock)} stars ({len(pm)} in KS window); real Gaia: {len(real)} ({len(pr)} in KS window)")
# exact (colour, mag) coincidences
sm = set(zip(np.round(mock.BP_RP, 6), np.round(mock.Gmag, 6)))
sr = set(zip(np.round(real.BP_RP, 6), np.round(real.Gmag, 6)))
print(f"stars with identical (BP-RP, G) to 1e-6 in both: {len(sm & sr)}")
print(f"decimal places: mock {mock.BP_RP.astype(str).str.split('.').str[1].str.len().median():.0f}, real {real.BP_RP.astype(str).str.split('.').str[1].str.len().median():.0f}")
# 2D KS mock vs real with the pipeline statistic (95th percentile), both directions
ks1, _ = ks_2d(pr, pm, rank2d(pr) / len(pr), 95.0)
ks2, _ = ks_2d(pm, pr, rank2d(pm) / len(pm), 95.0)
print(f"pipeline 2D KS (p95) real-as-reference vs mock: {ks1:.4f}; mock-as-reference vs real: {ks2:.4f}  (NGC 6791 null 0.0268 +- 0.0067, cut 0.0468)")
# compare the other mock realisations with mock 001 (the scale of pure sampling noise)
ks_mm = []
for i in range(2, 15):
    o = win(pd.read_csv(f"{H}/NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_{i:03d}.csv"))
    ks_mm.append(ks_2d(pm, o, rank2d(pm) / len(pm), 95.0)[0])
print(f"mock 001 vs mocks 002-014: KS mean {np.mean(ks_mm):.4f} sd {np.std(ks_mm):.4f}")
# simple morphology: median colour per 0.25 mag bin and the turnoff (bluest bin)
print("G bin | n real | n mock | median BP-RP real | mock | diff")
for a in np.arange(16.25, 18.0, 0.25):
    r = pr[(pr[:, 1] >= a) & (pr[:, 1] < a + 0.25)]; m = pm[(pm[:, 1] >= a) & (pm[:, 1] < a + 0.25)]
    print(f"  {a:.2f} | {len(r):4d} | {len(m):4d} | {np.median(r[:, 0]):.4f} | {np.median(m[:, 0]):.4f} | {np.median(m[:, 0]) - np.median(r[:, 0]):+.4f}")
