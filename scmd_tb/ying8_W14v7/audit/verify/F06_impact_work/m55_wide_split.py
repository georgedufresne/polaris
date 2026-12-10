"""Ying's M55 wide run: which box edge (mu floor 13.8 or E floor 0.08) carries the extra weight? Rule s=0.003, global min."""
import numpy as np, pandas as pd
d = pd.read_csv("/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/M55/utile/M55_chi2_2dks_wide_range.csv", usecols=["chi2", "age", "dm", "red"]); d = d[d.chi2 < 1]
w = np.exp(-0.5*((d.chi2-d.chi2.min())/0.003)**2); w /= w.sum(); a = d.age/1000
for lab, m in (("mu>=13.8 & E>=0.08 (narrow-ish)", (d.dm >= 13.8) & (d.red >= 0.08)), ("mu<13.8 & E>=0.08", (d.dm < 13.8) & (d.red >= 0.08)),
               ("mu>=13.8 & E<0.08", (d.dm >= 13.8) & (d.red < 0.08)), ("mu<13.8 & E<0.08", (d.dm < 13.8) & (d.red < 0.08)),
               ("E>=0.08 only (mu open)", d.red >= 0.08), ("mu 13.8-14.1 only (E open)", (d.dm >= 13.8) & (d.dm <= 14.1))):
    ww = w[m]; s = ww.sum(); ww = ww/s; mm = (ww*a[m]).sum()
    print(f"{lab:32s} weight {s:.3f} age {mm:.2f}+-{np.sqrt((ww*(a[m]-mm)**2).sum()):.2f} mu {(ww*d.dm[m]).sum():.3f} E {(ww*d.red[m]).sum():.4f} minKS {d.chi2[m].min():.4f}")
