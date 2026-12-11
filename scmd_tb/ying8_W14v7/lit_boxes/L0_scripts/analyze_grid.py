import pandas as pd, numpy as np
d = pd.read_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L0_scripts/grid_ext.csv")
e = d.ebv_nom
d["a606"] = d.A_F606W / e; d["a814"] = d.A_F814W / e; d["e68"] = (d.A_F606W - d.A_F814W) / e
d["R"] = d.A_F606W / (d.A_F606W - d.A_F814W); d["ebv_own"] = (d.A_B - d.A_V) / e; d["evi"] = (d.A_V - d.A_I) / e
d["e68_evi"] = d.e68 / d.evi; d["e68_own"] = d.e68 / d.ebv_own; d["a606_own"] = d.a606 / d.ebv_own
d["av"] = d.A_V / e; d["a606_minus_av"] = d.a606 - d.av
d["g2"] = d.A_G2 / e; d["bp2"] = d.A_BP2 / e; d["rp2"] = d.A_RP2 / e; d["ebprp2"] = d.bp2 - d.rp2
d["g3"] = d.A_G3 / e; d["bp3"] = d.A_BP3 / e; d["rp3"] = d.A_RP3 / e; d["ebprp3"] = d.bp3 - d.rp3
cols = ["a606", "a814", "e68", "R", "ebv_own", "evi", "e68_evi", "e68_own", "a606_own", "a606_minus_av"]
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
def sel(**k):
    m = np.ones(len(d), bool)
    for a, b in k.items():
        m &= np.isclose(d[a], b) if not isinstance(b, str) else (d[a] == b)
    return d[m]
print("=== T1: laws at R_V 3.1, E_nom 0.10; alpha-enhanced grids; TO/SGB/RGB")
rows = []
for law in ("CCM89", "O94", "F99"):
    for g in ("m20ak2", "m15ak2", "m10ak2", "m05ak2"):
        for T, lg in ((5250, 3.5), (5500, 3.5), (5750, 4.0), (6000, 4.0), (6250, 4.0), (6500, 4.0), (4500, 2.0), (4750, 2.5)):
            s = sel(grid=g, teff=T, logg=lg, law=law, rv=3.1, ebv_nom=0.10)
            if len(s): rows.append(s.iloc[0])
t1 = pd.DataFrame(rows)[["law", "feh", "teff", "logg"] + cols]
print(t1.round(3).to_string(index=False))
print("\n=== T2: summary TO 5750-6500 K logg 4.0, [Fe/H] -2.0..-0.5 (alpha), E 0.10, per law and R_V: mean [min-max]")
to = d[d.grid.isin(["m20ak2", "m15ak2", "m10ak2", "m05ak2"]) & d.teff.between(5750, 6500) & np.isclose(d.logg, 4.0) & np.isclose(d.ebv_nom, 0.10)]
for (law, rv), s in to.groupby(["law", "rv"]):
    print(f"{law:5s} {rv}: " + "  ".join(f"{c} {s[c].mean():.3f} [{s[c].min():.3f}-{s[c].max():.3f}]" for c in cols))
print("\n=== T2b: same, TO+SGB Teff 5000-7000, logg 3.5-4.5, [Fe/H] -2.5..-0.5")
to2 = d[d.grid.isin(["m25ak2", "m20ak2", "m15ak2", "m10ak2", "m05ak2"]) & d.teff.between(5000, 7000) & d.logg.between(3.5, 4.5) & np.isclose(d.ebv_nom, 0.10)]
for (law, rv), s in to2.groupby(["law", "rv"]):
    print(f"{law:5s} {rv}: " + "  ".join(f"{c} {s[c].mean():.3f} [{s[c].min():.3f}-{s[c].max():.3f}]" for c in ["a606", "a814", "e68", "R", "e68_evi", "e68_own"]))
print("\n=== T3: Teff dependence, F99 and CCM89 R_V 3.1, E 0.10, [Fe/H] -1.5 alpha, logg 4.0 (and 3.5)")
for law in ("F99", "CCM89"):
    s = d[(d.grid == "m15ak2") & (d.law == law) & np.isclose(d.rv, 3.1) & np.isclose(d.ebv_nom, 0.1) & d.logg.isin([3.5, 4.0])]
    print(law); print(s[["teff", "logg"] + cols].round(3).to_string(index=False))
print("\n=== T4: [Fe/H] / alpha dependence, F99 R_V 3.1, E 0.10, 6250 K logg 4.0")
s = d[(d.law == "F99") & np.isclose(d.rv, 3.1) & np.isclose(d.ebv_nom, 0.1) & np.isclose(d.teff, 6250) & np.isclose(d.logg, 4.0)]
print(s[["grid", "feh", "alpha"] + cols].round(3).to_string(index=False))
print("\n=== T5: non-linearity in E, 6250 K logg 4.0 [Fe/H] -1.5 alpha, R_V 3.1 (5500 K logg 3.5 in brackets)")
for law in ("CCM89", "O94", "F99"):
    s = d[(d.grid == "m15ak2") & (d.law == law) & np.isclose(d.rv, 3.1) & np.isclose(d.teff, 6250) & np.isclose(d.logg, 4.0)]
    s2 = d[(d.grid == "m15ak2") & (d.law == law) & np.isclose(d.rv, 3.1) & np.isclose(d.teff, 5500) & np.isclose(d.logg, 3.5)]
    print(law); x = s[["ebv_nom", "a606", "a814", "e68", "R", "ebv_own", "e68_evi", "e68_own"]].round(4)
    x["e68_sgb"] = s2.e68.values.round(4); x["R_sgb"] = s2.R.values.round(4); print(x.to_string(index=False))
d.to_pickle("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L0_scripts/grid_ext.pkl")
