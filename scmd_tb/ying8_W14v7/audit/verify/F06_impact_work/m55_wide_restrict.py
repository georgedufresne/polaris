"""Is Ying's M55 wide-box result (13.65-14.25, E 0.045-0.185) different from his narrow run because of the box?
Restrict the wide run to the narrow box (13.8-14.1, E 0.08-0.15) and recompute the rule age (s=0.003, min re-taken)."""
import numpy as np, pandas as pd
C = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M55/utile"
def rule(d, s=0.003):
    w = np.exp(-0.5*((d.chi2-d.chi2.min())/s)**2).values; w /= w.sum(); a = d.age.values/1000
    m = np.sum(w*a); return m, np.sqrt(np.sum(w*(a-m)**2)), np.sum(w*d.dm.values), np.sum(w*d.red.values), 1/np.sum(w**2), d.chi2.min()
for name, f in (("narrow", "M55_2dks_chi2.csv"), ("wide", "M55_chi2_2dks_wide_range.csv")):
    d = pd.read_csv(f"{C}/{f}", usecols=["chi2", "age", "dm", "red"]); d = d[d.chi2 < 1]
    inb = (d.dm >= 13.8) & (d.dm <= 14.1) & (d.red >= 0.08) & (d.red <= 0.15)
    for lab, dd in (("all", d), ("in narrow box", d[inb]), ("outside narrow box", d[~inb])):
        m, s, mu, E, neff, kmin = rule(dd)
        print(f"{name:6s} {lab:20s} n={len(dd):6d} KSmin {kmin:.4f} age {m:.2f}+-{s:.2f} mu {mu:.3f} E {E:.4f} n_eff {neff:.0f}")
    w = np.exp(-0.5*((d.chi2-d.chi2.min())/0.003)**2); w /= w.sum()
    print(f"       rule weight inside narrow box {w[inb].sum():.3f}; below mu 13.8 {w[d.dm<13.8].sum():.3f}; above 14.1 {w[d.dm>14.1].sum():.3f}; E<0.08 {w[d.red<0.08].sum():.3f}")
