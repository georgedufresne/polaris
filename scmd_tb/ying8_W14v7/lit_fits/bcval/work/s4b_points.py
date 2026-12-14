"""Step 4b: calibrators where they are valid. Residual = V-I(calibrator) - V-I(model) at the calibrator's Teff, log g, [Fe/H].
Dwarf/TO relations C10, GHB09 at log g 4.1; RM05 Table 8 giants at log g 2.0 (4750 K) / 2.5 (5000 K); CHARA benchmarks
(Karovicova et al. 2020 Table 7 Teff, log g, [Fe/H]; E(B-V) their Table 1; V-I: Gaia DR3 GSPC synthetic JKC (dl/viz/gaia_bench.csv)
or C10 Table 1 photoelectric (HD 140283: V 7.205, I 6.522)). E(V-I) = 1.25 E(B-V). V&C at FEHA = [Fe/H] + 0.2 ([a/Fe] 0.4)."""
import sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np, pandas as pd
from bclib import Mist, VC, Marcs
from s4_calibrators import C10, GHB, vi_simple, RM05T
mist, marcs = Mist(), Marcs("p04")
vcs = {}
def vc(T, g, F):
    k = round(F + 0.2, 2)
    if k not in vcs: vcs[k] = VC(k)
    return vcs[k](T, g, "vi")[0]
def models(T, g, F):
    return mist(T, g, F, "vi")[0], vc(T, g, F), marcs(T, g, max(F, -2.5), "vi")[0]
rows = []
for F in (-2.3, -1.0):
    for T in (6000, 6250, 6500):
        for nm, c in (("C10", C10), ("GHB09", GHB)):
            x, ok = vi_simple(c, T, F)
            m = models(T, 4.1, F)
            rows.append(dict(kind="dwarf rel", src=nm, T=T, logg=4.1, feh=F, vi=x, in_range=ok, d_MIST=x - m[0], d_VC=x - m[1], d_MARCS=x - m[2], sig_T=60 if nm == "C10" else 52))
for (k, F), tab in RM05T.items():
    for T, x in tab.items():
        if k == "g" and T in (4750, 5000) and F <= -1.0:
            g = 2.0 if T == 4750 else 2.5
            m = models(T, g, F if F > -2.5 else -2.5)
            rows.append(dict(kind="giant RM05 Tab8", src=f"RM05g{F:+.0f}", T=T, logg=g, feh=F, vi=x, in_range=True, d_MIST=x - m[0], d_VC=x - m[1], d_MARCS=x - m[2], sig_T=40))
        if k == "d" and T in (6000, 6250) and F <= -1.0:
            m = models(T, 4.1, F)
            rows.append(dict(kind="dwarf RM05 Tab8", src=f"RM05d{F:+.0f}", T=T, logg=4.1, feh=F, vi=x, in_range=True, d_MIST=x - m[0], d_VC=x - m[1], d_MARCS=x - m[2], sig_T=68))
gb = pd.read_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/dl/viz/gaia_bench.csv").set_index("star")
BENCH = {"HD 122563": (4635, 34, 1.404, -2.75, 0.003), "HD 2665": (4883, 95, 2.209, -2.10, 0.049),
         "HD 221170": (4248, 128, 1.251, -2.40, 0.061), "HD 175305": (4850, 118, 2.502, -1.52, 0.010),
         "HD 6755": (4888, 131, 2.685, -1.71, 0.010), "HD 140283": (5792, 55, 3.653, -2.29, 0.0)}
for s, (T, eT, g, F, ebv) in BENCH.items():
    if s == "HD 140283":
        vi_obs, src = 7.205 - 6.522, "C10 Tab1 photoelectric"
    else:
        vi_obs, src = gb.loc[s, "v_jkc_mag"] - gb.loc[s, "i_jkc_mag"], "Gaia DR3 GSPC"
    vi0 = vi_obs - 1.25 * ebv
    m = models(T, g, F)
    dT = (mist(T + 50, g, F, "vi")[0] - mist(T - 50, g, F, "vi")[0]) / 100
    rows.append(dict(kind="CHARA benchmark", src=f"{s} ({src})", T=T, logg=g, feh=F, vi=vi0, in_range=True, d_MIST=vi0 - m[0],
                     d_VC=vi0 - m[1], d_MARCS=vi0 - m[2], sig_T=eT, sig_vi=abs(dT) * eT))
d = pd.DataFrame(rows)
d.to_csv("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/s4b_points.csv", index=False, float_format="%.4f")
pd.set_option("display.width", 250)
print(d.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
print("\nHD 84937 check of Gaia GSPC V-I: Gaia %.3f vs C10 Table 1 photoelectric %.3f (V Gaia %.3f vs %.3f)" % (
    gb.loc["HD 84937", "v_jkc_mag"] - gb.loc["HD 84937", "i_jkc_mag"], 8.306 - 7.759, gb.loc["HD 84937", "v_jkc_mag"], 8.306))
