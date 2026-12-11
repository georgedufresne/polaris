"""CRITIC: independent reproduction of S1 preview numbers for one fit (prod, new box, Gaussian prior), written from
the rule in BOXES.md (not importing preview.py); uses the frozen posterior.weigh for the box variants."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import posterior as P
label, d, limf, (pm, pe), (mu0c, smu, E68c, sE) = sys.argv[1], sys.argv[2], sys.argv[3], json.loads(sys.argv[4]), json.loads(sys.argv[5])
R = 2.68
r = pd.read_csv(f"{d}/combined_2d_ks_results.csv", usecols=["ks_statistic","simulation_id","age_gyr","distance_modulus","extinction_ebv"])
lim_age = {int(k): v for k, v in json.load(open(limf)).items()}
r = r[r.age_gyr < r.simulation_id.map(lim_age) - 1e-6]
boot = pd.read_csv(f"{d}/bootstrap_2d_ks_results.csv")["ks_statistic"].values
cut = boot.mean() + 3*boot.std()
def summ(w, tag):
    p = w.P_KS_normalized.values/w.P_KS_normalized.sum(); a = w.age_gyr.values; m = (p*a).sum()
    print(f"{label} {tag}: age {m:.3f} +- {np.sqrt((p*(a-m)**2).sum()):.3f} rows {len(w)} runs {w.simulation_id.nunique()} "
          f"mu {(p*w.distance_modulus).sum():.3f} E {(p*w.extinction_ebv).sum():.4f}")
inp = r.distance_modulus.between(pm[0]-1e-6, pm[1]+1e-6) & r.extinction_ebv.between(pe[0]-1e-6, pe[1]+1e-6)
summ(P.weigh(r[inp], boot, cut), "prod")
m0 = r.distance_modulus - R*r.extinction_ebv
inb = m0.between(mu0c-3*smu, mu0c+3*smu) & r.extinction_ebv.between(max(0, E68c-3*sE)-1e-6, E68c+3*sE+1e-6)
summ(P.weigh(r[inb], boot, cut), "box")
q = r[r.ks_statistic <= cut].copy()
q["w"] = gaussian_kde(boot)(q.ks_statistic.values) * np.exp(-0.5*(((q.distance_modulus-R*q.extinction_ebv)-mu0c)/smu)**2 - 0.5*((q.extinction_ebv-E68c)/sE)**2)
q = q.loc[q.groupby(["simulation_id","age_gyr"])["w"].idxmax()]; q["P_KS_normalized"] = q.w
summ(q, "prior")
