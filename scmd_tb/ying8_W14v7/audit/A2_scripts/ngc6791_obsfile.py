#!/usr/bin/env python3
"""A2 side check: is the NGC 6791 'observed' file of the noco/W14 pipelines real Gaia photometry or a synthetic CMD?"""
import numpy as np, pandas as pd
ref = pd.read_csv("/dartfs-hpc/rc/home/8/f007058/NGC6791_referee_isochrones_sCMDs/chaboyer_DM13.280_EBV0.200_age8.3Gyr_001.csv")
real = pd.read_csv("/dartfs-hpc/rc/home/8/f007058/cleaned_ngc6791_no_blue_stragglers.csv")
for name, d in (("referee file", ref), ("cleaned Gaia", real)):
    w = d[(d.Gmag >= 16.25) & (d.Gmag <= 18.0)]
    dec = d.Gmag.astype(str).str.split(".").str[1].str.len()
    print(f"{name}: {len(d)} rows, {len(w)} with G 16.25-18.0, {((w.BP_RP >= 0.9) & (w.BP_RP <= 1.7)).sum()} also in BP-RP 0.9-1.7; "
          f"G decimals median {dec.median():.0f}")
# any exact matches of magnitudes between the two?
s = set(np.round(real.Gmag, 6))
print("referee G values found in the Gaia file (6 dp):", int(np.sum([round(g, 6) in s for g in ref.Gmag])), "of", len(ref))
