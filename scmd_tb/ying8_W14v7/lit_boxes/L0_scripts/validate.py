"""Validate synphot_ext against MIST (CCM89), CV14 (O94), SF11 Table 6 (F99, N=0.78) and CV18 (Gaia DR2)."""
import sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/L0_scripts")
from synphot_ext import *

print("law check: k(1um) CCM", k_ccm(np.array([1e4]), 3.1)[0], "F99", k_f99(np.array([1e4]), 3.1)[0],
      "| k(5470A) F99", k_f99(np.array([5470.]), 3.1)[0], "CCM", k_ccm(np.array([5470.]), 3.1)[0])
B = ["F606W", "F814W", "B", "V", "I", "G2", "BP2", "RP2", "G2e", "BP2e", "RP2e", "G2p", "BP2p", "RP2p", "G3", "BP3", "RP3"]
print("\n(1) CCM89 R_V 3.1, E_nom = 0.3/3.1 vs MIST (mist_ext_ratios.txt): per E_nom")
for g, T, lg, mist in (("m20ak2", 6000, 4.0, (2.878, 1.858, 1.020, 0.971)), ("m20ak2", 5500, 4.0, (2.862, 1.853, 1.009, 0.957)),
                       ("m10ak2", 6500, 4.0, (2.892, 1.864, 1.029, 0.972)), ("p02k2", 6000, 4.0, None)):
    fl = spec_on_grid(spec_file(g, T, lg)); e = 0.3 / 3.1
    m = ext_mags(fl, "CCM89", 3.1, e, B)
    print(f" {g} {T} {lg}: A606 {m['F606W']/e:.3f} A814 {m['F814W']/e:.3f} E68 {(m['F606W']-m['F814W'])/e:.3f} "
          f"EBVown {(m['B']-m['V'])/e:.3f} | MIST {mist}")
print("\n(2) O94 R_V 3.1, E_nom 0.10, log g 4.0 / 4.5 vs CV14 fit (log g 4.1)")
C14 = {"F606W": (2.5200, 0.8308, -0.4074, -0.0018), "F814W": (1.7763, 0.2522, -0.1227, 0.0)}
for g, z in (("m20ak2", -2.0), ("m10ak2", -1.0), ("p00k2", 0.0)):
    for T in (5500, 6000, 6500):
        for lg in (4.0, 4.5):
            fl = spec_on_grid(spec_file(g, T, lg)); m = ext_mags(fl, "O94", 3.1, 0.10, B)
            cv = [C14[f][0] + T/1e4*(C14[f][1] + C14[f][2]*T/1e4) + C14[f][3]*z for f in ("F606W", "F814W")]
            print(f" {g} {T} {lg}: A606 {m['F606W']/0.1:.3f} A814 {m['F814W']/0.1:.3f} | CV14 {cv[0]:.3f} {cv[1]:.3f}")
print("\n(3) SF11 Table 6: F99 R_V 3.1, N=0.78 at 1 um x SFD O94 (A(1um)/E = 1.2524), 7000 K log g 4.5 [M/H] -1 (non-alpha)")
dm1 = 0.78 * k_ccm(np.array([1e4]), 3.1, "o94")[0]
enom = dm1 / k_f99(np.array([1e4]), 3.1)[0]
print(f" E_F99,nom per E_SFD = {enom:.4f}")
for g in ("m10k2", "m10ak2"):
    fl = spec_on_grid(spec_file(g, 7000, 4.5)); m = ext_mags(fl, "F99", 3.1, enom * 0.01, B)
    r = {k: v / 0.01 for k, v in m.items()}
    print(f" {g}: per E_SFD (small E): F606W {r['F606W']:.3f} (SF11 2.471) F814W {r['F814W']:.3f} (1.526) "
          f"B {r['B']:.3f} (Landolt 3.626) V {r['V']:.3f} (2.742) I {r['I']:.3f} (1.505); B-V {r['B']-r['V']:.3f} (0.884)")
print("\n(4) Gaia DR2 vs CV18 (per E_nom 0.10, log g 4.0): CCM89 and O94; photon(rev) / energy(rev) / photon(DR2 proc.)")
C18 = {"G": (1.4013, 3.1406, -1.5626, -0.0101), "BP": (1.7895, 4.2355, -2.7071, -0.0253), "RP": (1.8593, 0.3985, -0.1771, 0.0026)}
for g, z in (("m20ak2", -2.0), ("p02k2", 0.2)):
    for T in (5500, 6000, 6500):
        fl = spec_on_grid(spec_file(g, T, 4.0)); cv = [C18[f][0] + T/1e4*(C18[f][1] + C18[f][2]*T/1e4) + C18[f][3]*z for f in ("G", "BP", "RP")]
        for law in ("CCM89", "O94"):
            m = ext_mags(fl, law, 3.1, 0.10, B); r = {k: v / 0.1 for k, v in m.items()}
            print(f" {g} {T} {law:5s}: G {r['G2']:.3f}/{r['G2e']:.3f}/{r['G2p']:.3f} BP {r['BP2']:.3f}/{r['BP2e']:.3f}/{r['BP2p']:.3f} "
                  f"RP {r['RP2']:.3f}/{r['RP2e']:.3f}/{r['RP2p']:.3f} | EDR3 G {r['G3']:.3f} BP {r['BP3']:.3f} RP {r['RP3']:.3f} | CV18 {cv[0]:.3f} {cv[1]:.3f} {cv[2]:.3f}")
