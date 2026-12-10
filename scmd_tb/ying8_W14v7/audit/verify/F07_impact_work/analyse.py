import sys; sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A5_work")
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
from a5_stats import boot_ks, wmean_sd, RED
out = []
for key in ["NGC4147_W", "NGC4147_yi", "NGC5053_W", "NGC5466_W", "NGC6362_W", "M55_W"]:
    d = pd.read_csv(f"agebias_{key}.csv"); m0, s0 = d.null_mean[0], d.null_sd[0]
    crn = d[d.crn]; rep = np.abs(crn.ks - crn.ks_grid).max()
    o = d[~d.crn].groupby(["run", "age"]).agg(ks_o=("ks", "mean"), ks_o_sd=("ks", "std"), ks_grid=("ks_grid", "first"),
                                             z=("z_grid", "first")).reset_index()
    o["b"] = (o.ks_o - o.ks_grid) / s0
    # bias vs age and z
    A = np.c_[np.ones(len(o)), o.age - o.age.mean(), o.z]
    coef, *_ = np.linalg.lstsq(A, o.b, rcond=None)
    res = o.b - A @ coef; se = np.sqrt(np.diag(np.linalg.inv(A.T @ A)) * res.var(ddof=3))
    pas = o[o.z <= 3]
    lo, hi = pas[pas.age < pas.age.median()], pas[pas.age >= pas.age.median()]
    # ages on the sample: CRN values vs other-seed values (fixed cell, no reprofiling), cut 3 sd, KDE weights
    b = boot_ks(key); kde = gaussian_kde(b)
    def age(ks, ages, k=3):
        m = ks <= m0 + k * s0
        if m.sum() == 0: return np.nan, 0
        return wmean_sd(ages[m], kde(ks[m]))[0], m.sum()
    a_crn = age(o.ks_grid.values, o.age.values); a_oth = age(o.ks_o.values, o.age.values)
    # same, with other-seed values shifted down by the median bias (pure ranking effect, cut unchanged in strictness)
    a_rank = age(o.ks_o.values - np.median(o.b) * s0, o.age.values)
    r = dict(key=key, n_cells=len(o), crn_replay_maxdiff=rep, bias_median=np.median(o.b), bias_mean=o.b.mean(),
             bias_mean_pass=pas.b.mean(), bias_young_half=lo.b.mean(), bias_old_half=hi.b.mean(), age_split=pas.age.median(),
             slope_per_Gyr=coef[1], slope_se=se[1], slope_z=coef[2], slope_z_se=se[2], seed_sd_over_nullsd=np.median(o.ks_o_sd) / s0,
             sample_age_crn=a_crn[0], n_pass_crn=a_crn[1], sample_age_otherseeds=a_oth[0], n_pass_oth=a_oth[1],
             sample_age_otherseeds_shifted=a_rank[0], n_pass_shift=a_rank[1])
    out.append(r)
df = pd.DataFrame(out).round(3); df.to_csv("agebias_summary.csv", index=False); print(df.T.to_string())
