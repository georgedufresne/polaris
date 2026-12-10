"""F06 impact: how much do the (mu, E) box edges move the strict-posterior age?
Method: weighted linear regression age = a + b*mu + c*E on the strict posterior (P_KS_normalized weights);
weighted truncated-normal MLE of the mu and E marginals on the box -> untruncated means/sds;
predicted untruncated age = mean + b*(mu_untr - <mu>) + c*(E_untr - <E>), sd from residual + b^2 s_mu^2 + c^2 s_E^2.
Validation: 47 Tuc D17 (mu<=13.45) -> predict the whole-grid (mu<=13.55) result."""
import json, numpy as np, pandas as pd
from scipy.stats import norm
from scipy.optimize import minimize
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS = [("M15 DSEP4 yingbox", f"{B}/m15_final_mc_refined", "strict_yingbox", (15.30, 15.60), (0.08, 0.12)),
        ("M15 W yingbox", f"{B}/m15_final_W14v7_1000_refined", "strict_yingbox", (15.30, 15.60), (0.08, 0.12)),
        ("M15 W whole", f"{B}/m15_final_W14v7_1000_refined", "strict", (15.15, 15.60), (0.0, 0.12)),
        ("M15 yingiso", f"{B}/m15_final_yingiso_refined", "strict", (15.30, 15.60), (0.0, 0.12)),
        ("47Tuc DSEP4 D17", f"{B}/tuc_final_mc_refined", "strict_D17", (13.15, 13.45), (0.0, 0.05)),
        ("47Tuc DSEP4 whole", f"{B}/tuc_final_mc_refined", "strict", (13.15, 13.55), (0.0, 0.05)),
        ("47Tuc W D17", f"{B}/tuc_final_W14v7_refined", "strict_D17", (13.15, 13.45), (0.0, 0.05)),
        ("47Tuc W whole", f"{B}/tuc_final_W14v7_refined", "strict", (13.15, 13.55), (0.0, 0.05))]
for cl in ["M30", "M55", "NGC4147", "NGC4147_yingiso", "NGC5053", "NGC5466", "NGC6362"]:
    d = f"{B}/ying8_W14v7/fits/{cl}_refined"; s = json.load(open(f"{d}/setup.json"))
    dm, eb = s["dm_grid"], s["ebv_grid"]
    FITS.append((cl, d, "strict", (dm[0], round(dm[1]-dm[2]/2, 3)), (eb[0], round(eb[1]-eb[2]/2, 4))))

from scipy.special import log_ndtr
def logdiff(a, b):
    # log(Phi(b) - Phi(a)) for a < b, stable in both tails
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    out = np.empty(a.shape)
    up = a > 0
    la, lb = log_ndtr(np.where(up, -b, a)), log_ndtr(np.where(up, -a, b))
    return lb + np.log1p(-np.exp(np.minimum(la - lb, -1e-15)))
def trunc_fit(x, w, lo, hi, step):
    # grid values as bins of width step (clipped to the box) -> binned truncated-normal likelihood;
    # mean restricted to box +- 1 box width, sigma to [step/2, 2 box widths]
    lo_e, hi_e = lo - step/2, hi + step/2; W = hi_e - lo_e
    a = np.clip(x - step/2, lo_e, hi_e); b = np.clip(x + step/2, lo_e, hi_e)
    def nll(p):
        m, s = p
        return -np.sum(w*(logdiff((a-m)/s, (b-m)/s) - logdiff((lo_e-m)/s, (hi_e-m)/s)))
    from scipy.optimize import minimize
    m0 = np.sum(w*x); s0 = np.sqrt(np.sum(w*(x-m0)**2)) + step
    best = None
    for mi in [m0, lo, hi, lo-0.5*W, hi+0.5*W]:
        for si in [s0, W/2, W]:
            r = minimize(nll, [mi, si], method="L-BFGS-B", bounds=[(lo_e-W, hi_e+W), (step/2, 2*W)])
            if best is None or r.fun < best.fun: best = r
    return best.x[0], best.x[1]

rows = []
print(f"{'fit':18s} {'mean':>6s} {'sd':>5s} {'b(Gyr/mag)':>10s} {'c(Gyr/E)':>8s} {'<mu>':>7s} {'mu_untr':>8s} {'s_mu':>5s} {'<E>':>6s} {'E_untr':>7s} {'s_E':>5s} {'pred mean':>9s} {'pred sd':>7s} {'P(mu out)':>9s}")
for name, d, v, (ml, mh), (el, eh) in FITS:
    t = pd.read_csv(f"{d}/posterior_{v}/posterior_weights.csv", usecols=["age_gyr", "distance_modulus", "extinction_ebv", "P_KS_normalized"])
    w = (t.P_KS_normalized/t.P_KS_normalized.sum()).values
    a, mu, E = t.age_gyr.values, t.distance_modulus.values, t.extinction_ebv.values
    X = np.c_[np.ones_like(mu), mu-np.sum(w*mu), E-np.sum(w*E)]
    coef = np.linalg.lstsq(X*np.sqrt(w)[:, None], a*np.sqrt(w), rcond=None)[0]
    res = a - X@coef; vres = np.sum(w*res**2)
    am, asd = np.sum(w*a), np.sqrt(np.sum(w*(a-np.sum(w*a))**2))
    mm, ms = trunc_fit(mu, w, ml, mh, 0.01); em, es = trunc_fit(E, w, el, eh, 0.001)
    # cap the untruncated widths at 3x the box width (unconstrained direction)
    dmu, dE = mm-np.sum(w*mu), em-np.sum(w*E)
    pm = am + coef[1]*dmu + coef[2]*dE
    psd = np.sqrt(vres + coef[1]**2*ms**2 + coef[2]**2*es**2)
    pout = 1-(norm.cdf((mh+0.005-mm)/ms)-norm.cdf((ml-0.005-mm)/ms))
    print(f"{name:18s} {am:6.2f} {asd:5.2f} {coef[1]:10.2f} {coef[2]:8.1f} {np.sum(w*mu):7.3f} {mm:8.3f} {ms:5.3f} {np.sum(w*E):6.3f} {em:7.3f} {es:5.3f} {pm:9.2f} {psd:7.2f} {pout:9.2f}")
    rows.append(dict(fit=name, mean=am, sd=asd, b=coef[1], c=coef[2], mu_mean=np.sum(w*mu), mu_untr=mm, s_mu=ms, E_mean=np.sum(w*E), E_untr=em, s_E=es, pred_mean=pm, pred_sd=psd, p_mu_outside=pout))
pd.DataFrame(rows).to_csv("extrap.csv", index=False)
