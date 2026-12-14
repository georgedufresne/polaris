"""Step 1: F606W-F814W and V-I vs Teff at dwarf/TO and giant gravities, [Fe/H] -2.3 and -1.0, four transformations.
Decomposition of V&C+Sirianni minus MIST into (a) V-I relation and (b) V,I->ACS step: S(.) = Sirianni synthetic."""
import sys; sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np, pandas as pd
from bclib import Mist, VC, Phx, Marcs, sirianni_synth as S
m, ph, mp = Mist(), Phx(), Marcs("p04")
rows = []
for feh, afe in ((-2.3, 0.4), (-1.0, 0.4)):
    feha = round(feh + 0.5 * afe, 2)
    vc = VC(feha); vc0 = VC(feh)
    for g in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5):
        for T in range(4500, 7001, 250):
            r = dict(feh=feh, logg=g, teff=T)
            r["mist_acs"] = m(T, g, feh)[0]; r["mist_vi"] = m(T, g, feh, "vi")[0]
            r["vc_acs"] = vc(T, g)[0]; r["vc_vi"] = vc(T, g, "vi")[0]
            r["vc0_acs"] = vc0(T, g)[0]
            r["phx_acs"] = ph(T, g, feh, afe)[0]; r["phx_vi"] = ph(T, g, feh, afe, "vi")[0]
            r["marcs_acs"] = mp(T, g, feh)[0]; r["marcs_vi"] = mp(T, g, feh, "vi")[0]
            rows.append(r)
d = pd.DataFrame(rows)
d["vc_m_mist"] = d.vc_acs - d.mist_acs
d["marcs_m_mist"] = d.marcs_acs - d.mist_acs
d["phx_m_mist"] = d.phx_acs - d.mist_acs
d["a_vi_part"] = S(d.vc_vi) - S(d.mist_vi)            # V&C V-I relation vs MIST V-I, through Sirianni
d["b_trans_part"] = S(d.mist_vi) - d.mist_acs          # Sirianni synthetic vs MIST's own V-I->ACS
d["b_trans_marcs"] = S(d.marcs_vi) - d.marcs_acs       # Sirianni synthetic vs MARCS's own V-I->ACS
d["b_trans_phx"] = S(d.phx_vi) - d.phx_acs
d["vi_vc_m_mist"] = d.vc_vi - d.mist_vi
d["vi_marcs_m_mist"] = d.marcs_vi - d.mist_vi
d.to_csv("../s1_tables.csv", index=False, float_format="%.4f")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
for feh in (-2.3, -1.0):
    for gs, name in (((4.0, 4.5), "dwarf/TO"), ((1.5, 2.0, 2.5, 3.0, 3.5), "giant/SGB")):
        x = d[(d.feh == feh) & d.logg.isin(gs)]
        if name == "dwarf/TO": x = x[x.teff >= 5250]
        else: x = x[x.teff <= 5750]
        print(f"\n[Fe/H] {feh} {name}")
        print(x[["logg", "teff", "mist_acs", "vc_acs", "marcs_acs", "phx_acs", "vc_m_mist", "marcs_m_mist", "phx_m_mist",
                 "mist_vi", "vc_vi", "marcs_vi", "phx_vi", "a_vi_part", "b_trans_part", "b_trans_marcs"]].to_string(index=False, float_format=lambda v: f"{v:+.3f}" if abs(v) < 0.2 else f"{v:.3f}"))
