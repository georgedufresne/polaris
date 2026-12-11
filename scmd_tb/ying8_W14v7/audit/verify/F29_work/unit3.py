"""unit2.py with the run as 7th argument; results3.csv. Like unit.py, generalised: <cluster M55|NGC5466> <age_myr> <used|right> <ndraw> <seed> <deltaMag>. His KS2d settings are
1,000,000 draws and deltaMag 3.0 (Catherine/<CL>/simulateCMD/runsCMD.py:12-13). (dm, red) restricted to his
global_var.define_range box. Appends to results3.csv."""
import os, sys, time, subprocess, numpy as np, pandas as pd
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import minimize
sys.dont_write_bytecode = True
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_martin_replica")
import martin_ks_verbatim as mk
W = os.path.dirname(os.path.abspath(__file__))
cl, age, which, ndraw, seed, dmag = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
RUN = int(sys.argv[7])
CFG = {"M55": dict(run=RUN, iso=f"{W}/feh190cmd.{RUN}", pdmf="-0.83", binary="0.04", box=(13.7, 14.2, 0.05, 0.15),
                   bdir=f"{W}/build_{which}", wd=f"{W}/m55d3_run_{which}"),
       "NGC5466": dict(run=RUN, iso=f"{W}/feh200cmd.{RUN}", pdmf="-1.14", binary="0.066", box=(15.95, 16.25, 0.0, 0.03),
                       bdir=f"{W}/n5466_build_{which}", wd=f"{W}/n5466_run_{which}")}[cl]
OBS = f"/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/{cl}/simulateCMD/{cl}_fitstars_2dKS_ZPCR.dat"
d0, d1, r0, r1 = CFG["box"]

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
        if not (d0 <= th[0] <= d1 and r0 <= th[1] <= r1):
            return 1.0
        v = self.evaluate(th); return float(v) if np.isfinite(v) else 1.0

bdir = CFG["bdir"]; exe = f"{bdir}/MakeTestCMD_s{seed}"
if not os.path.exists(exe):
    src = open(f"{bdir}/random.f90").read().replace("seed(:) = 4242", f"seed(:) = {seed}")
    os.makedirs(f"{bdir}/s{seed}", exist_ok=True)
    open(f"{bdir}/s{seed}/random.f90", "w").write(src)
    subprocess.run(f"cd {bdir} && cp define_errors.f90 real_precision.f MakeTestCMD.f90 s{seed}/ && cd s{seed} && gfortran -c real_precision.f && gfortran -c define_errors.f90 && gfortran -c random.f90 && gfortran MakeTestCMD.f90 define_errors.o random.o real_precision.o -o {exe}", shell=True, check=True)
t0 = time.time()
p = subprocess.run([exe, CFG["iso"], CFG["pdmf"], CFG["binary"], ndraw, f"{age:05d}", dmag], cwd=CFG["wd"], capture_output=True, text=True)
out = f"{CFG['wd']}/mc{CFG['run']}.a{age:05d}"
assert p.returncode == 0 and os.path.exists(out), p.stdout[-500:]
ks = KS(); n = ks.load(out)
grid = [(d, r) for d in np.linspace(d0, d1, 13) for r in np.linspace(r0, r1, 9)]
vals = [ks.safe(g) for g in grid]
x0 = grid[int(np.argmin(vals))]
res = minimize(ks.safe, x0, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-5,
               initial_simplex=[x0, (min(x0[0] + 0.02, d1), x0[1]), (x0[0], min(x0[1] + 0.005, r1)) if x0[1] < r1 else (x0[0], x0[1] - 0.005)]))
best = min(min(vals), res.fun); bx = res.x if res.fun <= min(vals) else x0
os.remove(out)
row = dict(cluster=cl, run=RUN, age_myr=age, anchor=which, seed=seed, ndraw=int(ndraw), dmag=float(dmag), n_scmd=n, ks=best, dm=bx[0],
           red=bx[1], ks_grid=min(vals), t=round(time.time() - t0, 1))
pd.DataFrame([row]).to_csv(f"{W}/results3.csv", mode="a", header=not os.path.exists(f"{W}/results3.csv"), index=False)
print(row, flush=True)
