"""F08 impact: posterior ages on the EXISTING refined grids with monotone Gaussian weights exp(-0.5((KS-KSmin)/s)^2)
for several s (in null sd units), all (run, age) best cells.  Compared with the strict rule (A5 table)."""
import importlib.util, numpy as np, pandas as pd
A5 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work"
spec = importlib.util.spec_from_file_location("a5s", f"{A5}/a5_stats.py"); a5s = importlib.util.module_from_spec(spec); spec.loader.exec_module(a5s)
rows = []
for key in ["NGC4147_W", "NGC4147_yi", "NGC5053_W", "NGC5466_W", "NGC6362_W", "M55_W", "M30_W", "Tuc_W", "Tuc_D4", "M15_W_grid", "M15_D4_grid", "M15_yi"]:
    red = pd.read_csv(f"{A5}/red/{key}.csv", usecols=["run", "age", "ks"])
    nsd = a5s.boot_ks(key).std()
    kmin = red.ks.min()
    r = dict(key=key, null_sd=round(nsd, 4), best_age=float(red.loc[red.ks.idxmin(), "age"]))
    for f in (0.707, 0.5, 0.3, 0.2, 0.1):
        w = np.exp(-0.5 * ((red.ks - kmin) / (f * nsd)) ** 2)
        m, s = a5s.wmean_sd(red.age.values, w.values)
        neff = w.sum() ** 2 / (w ** 2).sum()
        r[f"age_s{f}"] = round(m, 2); r[f"sd_s{f}"] = round(s, 2); r[f"neff_s{f}"] = int(neff)
    rows.append(r)
o = pd.DataFrame(rows); o.to_csv("reweight.csv", index=False)
pd.set_option("display.width", 300); print(o.to_string(index=False))
