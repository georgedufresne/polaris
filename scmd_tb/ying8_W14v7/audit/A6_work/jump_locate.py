"""Where are the largest mass-adjacent steps of a pyeep DSEP4 block inside the window, and what is the error of linear
interpolation in mass there (compared with the midpoint of a quadratic through 3 neighbours)?"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd.model import BCTable, ISO_COLUMNS
path, bcf, age, lo, hi = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
df = pd.read_csv(path, sep=r"\s+", comment="#", header=None, names=ISO_COLUMNS)
a = np.unique(df.isochrone_age_yr); b = df[df.isochrone_age_yr == a[np.argmin(abs(a - age * 1e9))]].sort_values("initial_mass")
m = BCTable(bcf).absolute(b); v = m["F606W"]; c = v - m["F814W"]; ms = b.initial_mass.values; eep = b.EEP.values
k = np.where((v >= lo) & (v <= hi))[0]; k = np.arange(k[0], k[-1] + 1)
ito = k[np.argmin(c[k])]
dv = np.abs(np.diff(v[k])); top = np.argsort(dv)[::-1][:6]
print(f"{path.split('/')[-3]} {age} Gyr: TO M606 {v[ito]:.3f} VI {c[ito]:.4f} mass {ms[ito]:.4f}")
for t in sorted(top):
    i = k[t]
    # curvature check: quadratic in mass through i-1,i,i+1,i+2 vs linear between i,i+1
    j = [x for x in (i - 1, i, i + 1, i + 2) if 0 <= x < len(v)]
    mm = 0.5 * (ms[i] + ms[i + 1])
    pv = np.polyfit(ms[j], v[j], 2); pc = np.polyfit(ms[j], c[j], 2)
    lv = 0.5 * (v[i] + v[i + 1]); lc = 0.5 * (c[i] + c[i + 1])
    print(f"  step M606 {v[i]:.3f}->{v[i+1]:.3f} (dV {v[i+1]-v[i]:+.3f}, dC {c[i+1]-c[i]:+.4f}) mass {ms[i]:.4f}->{ms[i+1]:.4f} EEP {eep[i]:.0f}->{eep[i+1]:.0f} "
          f"{'below TO' if i < ito else 'above TO'}; linear-vs-quadratic midpoint: dV {1000*(lv-np.polyval(pv,mm)):+.1f} dC {1000*(lc-np.polyval(pc,mm)):+.2f} mmag")
