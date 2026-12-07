#!/usr/bin/env python3
"""setup.json of each cluster's W v7 fit (fits/<cl>/), made from the M15 1000-set W fit's setup
(../m15_final_W14v7_1000/setup.json: our pipeline -- ridge cut, joint "nearest" artificial-star errors with the crowding
metric, completeness-corrected radii from the raw photometry, common random numbers, zero-point map, E(V-I) colour
shift) with only the cluster's own values changed:

- photometry, artificial stars, fiducial, AST zero points, short/long boundaries, turnoff colour: inputs/<cl>/
  (prep_cluster.py, from the ACS Treasury files);
- subgiant point (centre of the +/- 2 mag window): Ying's, read off her fit-star files (window = SGB +/- 2; M15 and
  47 Tuc used her values too); NGC 6362 has no file, so the prep rule's value (which lies 0.02-0.07 fainter than hers
  for the other seven clusters);
- prior box (mu, E(V-I)): Ying et al. 2025 Table 4; grid steps 0.01, E refined in 0.001 (fits/<cl>/refine/
  setup_override.json);
- mass function slope and binary fraction: her Table 5 (binary = Milone et al. 2012 f(q>0.5), WFC field; slopes as
  Sollima & Baumgardt 2017 / Ebrahimi et al. 2020 in literature/gc_mass_functions.csv, NGC 4147 0.03 from her table);
- bolometric corrections: MIST ACS/WFC at the 0.25-dex [Fe/H] node nearest the cluster's (M15 used -2.25 for -2.27);
- the M15 settings that are positions in the CMD, moved with the cluster: colour windows (turnoff - 0.2 to + 0.8; M15
  0.3-1.3), ridge colour box (turnoff - 0.17 to + 0.43, widened if the fiducial leaves it), blue-straggler box (colour
  turnoff - 0.12 to + 0.08, F606W SGB - 1.52 to - 0.27), zero-point reference stars (SGB + 0.66 to + 1.96);
- ages 8.0-17.0 Gyr in 0.1 (W isochrones of emul_W14/gc_v7/iso_<key>w1000).
    make_setups.py [CLUSTER ...]"""
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd

H = os.path.dirname(os.path.abspath(__file__))
B = "/dartfs-hpc/scratch/f007058/scmd_tb"
G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
CATH = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine"
BASE = f"{B}/m15_final_W14v7_1000/setup.json"
CL = {   # Table 4 box, Table 5 slope / binaries, Ying's SGB (fit-star window centre), BC node
    "NGC4147": dict(key="ngc4147", dm=(16.2, 16.5), ebv=(0.0, 0.03), imf=0.03, binf=0.029, sgb=19.77, bc="fehm175"),
    "NGC5053": dict(key="ngc5053", dm=(16.1, 16.4), ebv=(0.0, 0.03), imf=-1.26, binf=0.073, sgb=19.45, bc="fehm225"),
    "NGC5466": dict(key="ngc5466", dm=(15.95, 16.25), ebv=(0.0, 0.03), imf=-1.14, binf=0.066, sgb=19.28, bc="fehm200"),
    "M55": dict(key="m55", dm=(13.8, 14.1), ebv=(0.08, 0.15), imf=-0.83, binf=0.040, sgb=17.29, bc="fehm200"),
    "NGC6362": dict(key="ngc6362", dm=(14.40, 14.80), ebv=(0.05, 0.10), imf=-0.58, binf=0.046, sgb=None, bc="fehm100"),
    "M30": dict(key="m30", dm=(14.6, 14.9), ebv=(0.0, 0.10), imf=-0.80, binf=0.012, sgb=18.00, bc="fehm225"),
}


def ying_file(cl):
    for f in (f"{CATH}/{cl}/simulateCMD/{cl}_fitstars_2dKS_ZPCR.dat", f"{CATH}/{cl}/simulateCMD/{cl}_fitstars_2dKS.dat"):
        if os.path.exists(f):
            return f
    return None


def build(cl):
    c = CL[cl]
    p = json.load(open(f"{H}/inputs/{cl}/prep.json"))
    inp = f"{H}/inputs/{cl}"
    yf = ying_file(cl)
    if yf:                                       # her fit stars, kept next to ours for comparison (not fitted)
        shutil.copyfile(yf, f"{inp}/ying_{os.path.basename(yf)}")
        d = pd.read_csv(yf)
        lo, hi = d.v.max() - 2.0, d.v.min() + 2.0      # her window SGB +/- 2 brackets her SGB
        assert lo - 0.005 <= c["sgb"] <= hi + 0.005, (cl, c["sgb"], lo, hi)
        obs = f"{inp}/ying_{os.path.basename(yf)}"
    else:
        obs = f"{inp}/fiducial_lines.csv"        # read first and replaced by the ridge-cut stars (cut = ridge)
    sgb = c["sgb"] if c["sgb"] is not None else p["sgb_v"]
    to = p["msto_vi"]
    s = json.load(open(BASE))
    box = [round(to - 0.17, 3), round(to + 0.43, 3)]
    fid = pd.read_csv(f"{inp}/fiducial_lines.csv")
    inwin = fid[(fid.v > sgb - 2.3) & (fid.v < sgb + 2.3)]
    box = [min(box[0], round(inwin.vi.min() - 0.1, 3)), max(box[1], round(inwin.vi.max() + 0.1, 3))]
    s.update(
        name=cl,
        iso=f"{G}/iso_{c['key']}w1000/{{run}}/isos/isochrones_example.txt",
        obs=obs, fit_stars=obs, obs_raw=f"{inp}/{cl}.dat", ast=f"{inp}/{cl}artstars.csv",
        fiducial=f"{inp}/fiducial_lines.csv",
        bc=f"{H}/inputs/bc/bc_mist_acs_wfc_{c['bc']}.npz",
        ages=[round(8.0 + 0.1 * i, 1) for i in range(91)],
        dm_grid=[c["dm"][0], round(c["dm"][1] + 0.005, 3), 0.01],
        ebv_grid=[c["ebv"][0], round(c["ebv"][1] + 0.0025, 4), 0.01],
        chunk=13,
        kde_window=[[round(to - 0.2, 3), round(to + 0.8, 3)], [round(sgb - 2, 3), round(sgb + 2, 3)]],
        ks_window=[[round(to - 0.2, 3), round(to + 0.8, 3)], [round(sgb - 2, 3), round(sgb + 2, 3)]],
        imf_slope=c["imf"], binary_fraction=c["binf"],
        zp_v=p["zp_v"], zp_i=p["zp_i"], short_long_v=p["short_long_v"], short_long_i=p["short_long_i"], sgb_v=sgb,
        zp_ref=[round(sgb + 0.66, 3), round(sgb + 1.96, 3)],
        ridge_box_color=box,
        ridge_exclude=[[[round(to - 0.12, 3), round(to + 0.08, 3)], [round(sgb - 1.52, 3), round(sgb - 0.27, 3)]]],
    )
    out = f"{H}/fits/{cl}"
    os.makedirs(f"{out}/refine", exist_ok=True)
    json.dump(s, open(f"{out}/setup.json", "w"), indent=1)
    json.dump({"ebv_grid": [c["ebv"][0], round(c["ebv"][1] + 0.0005, 4), 0.001]},
              open(f"{out}/refine/setup_override.json", "w"))
    if not os.path.exists(f"{out}/code"):
        os.symlink(f"{B}/m15_final_W14v7_1000/code", f"{out}/code")
    changed = {k: s[k] for k in ("sgb_v", "zp_v", "zp_i", "short_long_v", "short_long_i", "dm_grid", "ebv_grid",
                                 "imf_slope", "binary_fraction", "ridge_box_color", "ridge_exclude", "zp_ref",
                                 "kde_window")}
    print(f"{cl}: SGB {sgb} ({'Ying' if c['sgb'] is not None else 'prep rule'}; rule {p['sgb_v']}), turnoff colour "
          f"{to:.3f}, obs file {os.path.basename(obs)}\n  {json.dumps(changed)}")


if __name__ == "__main__":
    for cl in (sys.argv[1:] or list(CL)):
        build(cl)
