"""One (age, anchor, seed) unit of M. Ying's M55 2D-KS fit with SGBartStar as used (-14.08,-14.14) or as it should be
(-13.70,-13.553): his MakeTestCMD (fixed seed), his KS_2d.evaluate (verbatim copy), coarse (dm, red) grid + Nelder-Mead.
usage: unit.py <age_myr> <used|right> <ndraw> <seed> -> appends to results.csv"""
import os, sys, time, subprocess, numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import minimize
sys.dont_write_bytecode = True
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_martin_replica")
import martin_ks_verbatim as mk
W = os.path.dirname(os.path.abspath(__file__))
OBS = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M55/simulateCMD/M55_fitstars_2dKS_ZPCR.dat"
age, which, ndraw, seed = int(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4])
RUN = 23221

class KS(mk.KS_2d):
    def __init__(self):
        self.VVI = True
        obs = pd.read_csv(OBS)[["vi", "v"]].to_numpy(); obs[:, 1] = -obs[:, 1]
        self.obs_data = obs
        self.Obs_cdf = self.rankn(obs) / len(obs)
        o = np.lexsort((self.obs_data[:, 0], self.obs_data[:, 1]))
        self.obs_data, self.Obs_cdf = self.obs_data[o], self.Obs_cdf[o]
    def load(self, path):
        s = pd.read_csv(path, sep=r"\s+", names=["vi", "v"], skiprows=3)
        self.fit_values = s.values; self.fit_values[:, 1] = -self.fit_values[:, 1]
        self.ff = LinearNDInterpolator(self.fit_values, self.rankn(self.fit_values) / len(self.fit_values), fill_value=0)
        return len(self.fit_values)
    def safe(self, th):
        v = self.evaluate(th); return float(v) if np.isfinite(v) else 1.0

# binary rebuilt per seed: patch seed value in a seed-specific copy
bdir = f"{W}/build_{which}"
exe = f"{bdir}/MakeTestCMD_s{seed}"
if not os.path.exists(exe):
    src = open(f"{bdir}/random.f90").read().replace("seed(:) = 4242", f"seed(:) = {seed}")
    open(f"{bdir}/random_s{seed}.f90", "w").write(src)
    subprocess.run(f"cd {bdir} && mkdir -p s{seed} && cp random_s{seed}.f90 s{seed}/random.f90 && cp define_errors.f90 real_precision.f MakeTestCMD.f90 s{seed}/ && cd s{seed} && gfortran -c real_precision.f && gfortran -c define_errors.f90 && gfortran -c random.f90 && gfortran MakeTestCMD.f90 define_errors.o random.o real_precision.o -o {exe}", shell=True, check=True)
wd = f"{W}/run_{which}"
t0 = time.time()
p = subprocess.run([exe, f"{W}/feh190cmd.{RUN}", "-0.83", "0.04", ndraw, f"{age:05d}", "2.0"], cwd=wd, capture_output=True, text=True)
out = f"{wd}/mc{RUN}.a{age:05d}"
assert p.returncode == 0 and os.path.exists(out), p.stdout[-500:]
ks = KS(); n = ks.load(out); t1 = time.time()
grid = [(d, r) for d in np.arange(13.80, 14.151, 0.025) for r in np.arange(0.06, 0.131, 0.01)]
vals = [ks.safe(g) for g in grid]
x0 = grid[int(np.argmin(vals))]
res = minimize(ks.safe, x0, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-5, initial_simplex=[x0, (x0[0] + 0.02, x0[1]), (x0[0], x0[1] + 0.01)]))
best = min(min(vals), res.fun)
bx = res.x if res.fun <= min(vals) else x0
os.remove(out)
row = dict(age_myr=age, anchor=which, seed=seed, ndraw=int(ndraw), n_scmd=n, ks=best, dm=bx[0], red=bx[1], ks_grid=min(vals),
           t=round(time.time() - t0, 1))
pd.DataFrame([row]).to_csv(f"{W}/results.csv", mode="a", header=not os.path.exists(f"{W}/results.csv"), index=False)
print(row, flush=True)
