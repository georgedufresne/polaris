"""F16 verification: strict rule (posterior.py weigh) vs equal weights vs monotone variants.
Independent of A5 scripts: ying8 fits from raw combined CSV; M15/47 Tuc from A5 red/ per-(run,age) minima (spot-checked)."""
import json, sys, numpy as np, pandas as pd
from scipy.stats import gaussian_kde
B = "/dartfs-hpc/scratch/f007058/scmd_tb/"
RED = B + "ying8_W14v7/audit/A5_work/red/"
fits = {}
for cl in ["NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362", "M55", "M30"]:
    fits[cl] = ("raw", B + f"ying8_W14v7/fits/{cl}_refined")
for key in ["M15_W", "M15_D4", "M15_W_grid", "Tuc_D4", "Tuc_W"]:
    fits[key] = ("red", key)
YING = {"NGC4147": 12.48, "NGC4147_yingiso": 12.48, "NGC5053": 13.14, "NGC5466": 11.82, "NGC6362": 11.61,
        "M55": 12.22, "M30": 12.57, "M15_W": 13.39, "M15_D4": 13.39, "M15_W_grid": 13.39, "Tuc_D4": 11.76, "Tuc_W": 11.76}

def wmean(a, w):
    w = np.asarray(w, float); m = np.sum(a * w) / w.sum(); return m, np.sqrt(np.sum(w * (a - m) ** 2) / w.sum())

rows = []
for key, (kind, src) in fits.items():
    if kind == "raw":
        df = pd.read_csv(src + "/combined_2d_ks_results.csv", usecols=["ks_statistic", "simulation_id", "age_gyr"])
        runs = set(np.loadtxt(src + "/runs.txt", dtype=int).ravel()) if False else None
        cells = df.groupby(["simulation_id", "age_gyr"], as_index=False)["ks_statistic"].min()
        cells.columns = ["run", "age", "ks"]
        d = src
    else:
        cells = pd.read_csv(RED + key + ".csv", usecols=["run", "age", "ks"])
        d = json.load(open(RED + key + "_meta.json"))["dir"]
    boot = pd.read_csv(d + "/bootstrap_2d_ks_results.csv", usecols=["ks_statistic"])["ks_statistic"].values
    mu, sd = boot.mean(), boot.std()
    lim = mu + 3 * sd
    kde = gaussian_kde(boot, bw_method="scott")
    xs = np.linspace(boot.min(), boot.max(), 2000); mode = xs[np.argmax(kde(xs))]
    p = cells[cells.ks <= lim].copy()
    p["w"] = kde(p.ks.values)
    p["z"] = (p.ks - mu) / sd
    a_strict, s_strict = wmean(p.age.values, p.w)
    a_uni, s_uni = wmean(p.age.values, np.ones(len(p)))
    # minimal monotone fix: density capped at its mode value for KS below the mode
    wcap = kde(np.maximum(p.ks.values, mode))
    a_cap, _ = wmean(p.age.values, wcap)
    # weight by z band
    zb = [p.w[p.z < 0].sum(), p.w[(p.z >= 0) & (p.z < 1)].sum(), p.w[(p.z >= 1) & (p.z < 2)].sum(), p.w[p.z >= 2].sum()]
    zb = np.array(zb) / p.w.sum()
    # weight ratio of lowest-KS passing cell to a z=0 cell
    ratio_best_to_z0 = kde(p.ks.min())[0] / kde(mu)[0]
    best = cells.ks.min()
    g = lambda s: wmean(cells.age.values, np.exp(-0.5 * ((cells.ks.values - best) / s) ** 2))[0]
    # survival p-value weight (monotone), all cells
    sb = np.sort(boot)
    pv = 1 - np.searchsorted(sb, cells.ks.values, side="left") / len(sb)
    a_pv = wmean(cells.age.values, pv)[0] if pv.sum() > 0 else np.nan
    rows.append(dict(fit=key, n_cells_pass=len(p), runs=p.run.nunique(), null_mean=mu, null_sd=sd, null_mode=mode,
                     best_z=(best - mu) / sd, w_best_over_w_z0=ratio_best_to_z0,
                     age_strict=a_strict, sd_strict=s_strict, age_uniform=a_uni, uni_minus_strict=a_uni - a_strict,
                     age_capped_kde=a_cap, cap_minus_strict=a_cap - a_strict,
                     wz_lt0=zb[0], wz_01=zb[1], wz_12=zb[2], wz_23=zb[3],
                     age_gauss_sd_sqrt2=g(sd / np.sqrt(2)), age_gauss_sd=g(sd), age_gauss_sd_4=g(sd / 4),
                     age_pvalue=a_pv, ying=YING[key]))
    print(key, "done", file=sys.stderr)
out = pd.DataFrame(rows).set_index("fit")
out.to_csv(sys.argv[1])
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(out.round(4).T)
