"""F06 fact check: strict-posterior weight on prior-box edges (exact grid edges) and weighted corr(age, mu)."""
import json, numpy as np, pandas as pd
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
# (name, dir, variant, mu box, E box) ; boxes from setup.json unless the posterior variant restricts them
FITS = [("M15 DSEP4 yingbox", f"{B}/m15_final_mc_refined", "strict_yingbox", (15.30, 15.60), (0.08, 0.12)),
        ("M15 W yingbox", f"{B}/m15_final_W14v7_1000_refined", "strict_yingbox", (15.30, 15.60), (0.08, 0.12)),
        ("M15 W whole", f"{B}/m15_final_W14v7_1000_refined", "strict", (15.15, 15.60), (0.0, 0.12)),
        ("M15 yingiso", f"{B}/m15_final_yingiso_refined", "strict", (15.30, 15.60), (0.0, 0.12)),
        ("47Tuc DSEP4 D17", f"{B}/tuc_final_mc_refined", "strict_D17", (13.15, 13.45), (0.0, 0.05)),
        ("47Tuc W D17", f"{B}/tuc_final_W14v7_refined", "strict_D17", (13.15, 13.45), (0.0, 0.05)),
        ("47Tuc DSEP4 whole", f"{B}/tuc_final_mc_refined", "strict", (13.15, 13.55), (0.0, 0.05)),
        ("47Tuc W whole", f"{B}/tuc_final_W14v7_refined", "strict", (13.15, 13.55), (0.0, 0.05))]
for cl in ["M30", "M55", "NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362"]:
    d = f"{B}/ying8_W14v7/fits/{cl}_refined"; s = json.load(open(f"{d}/setup.json"))
    dm, eb = s["dm_grid"], s["ebv_grid"]
    FITS.append((cl, d, "strict", (dm[0], round(dm[1]-dm[2]/2, 3)), (eb[0], round(eb[1]-eb[2]/2, 4))))
def wcorr(x, y, w):
    mx, my = np.sum(w*x), np.sum(w*y); return np.sum(w*(x-mx)*(y-my))/np.sqrt(np.sum(w*(x-mx)**2)*np.sum(w*(y-my)**2))
print(f"{'fit':20s} {'mubox':13s} {'Ebox':11s} {'rows':>5s} {'mu_lo':>6s} {'mu_hi':>6s} {'hi-1':>6s} {'E_lo':>6s} {'E_hi':>6s} {'ANY':>6s} {'ANY+1':>6s} {'ageTop':>6s} {'c(a,mu)':>7s} {'c(a,E)':>7s} {'mean age':>8s} {'dmrange'}")
for name, d, v, (ml, mh), (el, eh) in FITS:
    t = pd.read_csv(f"{d}/posterior_{v}/posterior_weights.csv", usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
    w = (t.P_KS_normalized / t.P_KS_normalized.sum()).values
    mu, E, a = t.distance_modulus.values, t.extinction_ebv.values, t.age_gyr.values
    lo = np.abs(mu-ml) < 5e-4; hi = np.abs(mu-mh) < 5e-4; hi1 = mu >= mh-0.0105
    elo = np.abs(E-el) < 5e-5; ehi = np.abs(E-eh) < 5e-5
    any_ = lo | hi | elo | ehi; any1 = (mu <= ml+0.0105) | hi1 | (E <= el+0.00105) | (E >= eh-0.00105)
    s = json.load(open(f"{d}/setup.json")); at = a >= max(s["ages"])-0.05
    print(f"{name:20s} {ml:.2f}-{mh:.2f} {el:.3f}-{eh:.3f} {len(t):5d} {w[lo].sum():6.3f} {w[hi].sum():6.3f} {w[hi1].sum():6.3f} {w[elo].sum():6.3f} {w[ehi].sum():6.3f} {w[any_].sum():6.3f} {w[any1].sum():6.3f} {w[at].sum():6.3f} {wcorr(a,mu,w):7.3f} {wcorr(a,E,w):7.3f} {np.sum(w*a):8.3f} {mu.min():.3f}-{mu.max():.3f} E {E.min():.3f}-{E.max():.3f}")
