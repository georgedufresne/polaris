#!/usr/bin/env python3
"""Setups of the literature-box refits (lit_fits/fits/<FIT>/), changing ONE thing relative to the production fit: the
(mu, E) grid. New grid = union of the production grid and the +-4 sigma literature rectangle of lit_boxes/boxes.csv
(columns grid4_mu606_lo/hi, grid4_E68_lo/hi; S1_boxes rule, after the critic's fixes), on the production 0.01 nodes;
the KS refinement override keeps E steps of 0.001 over the new E range. Everything else (isochrones, runs, age limits,
statistics settings, CRN seed) is copied from the production fit, except where FITS says otherwise (M55A: the
alpha-corrected W sets; M30/M55 Ying-iso: his isochrones, made by tests/convert_ying_iso.py, as NGC4147_yingiso).
    make_lit_setups.py FIT [FIT ...]     (FIT names: see FITS; prints the grids)
Refuses to overwrite an existing setup.json with different grids (restart-safe)."""
import json
import math
import os
import sys

import pandas as pd

E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
L = f"{E}/lit_fits"
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
CODE = "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code"
YING_AGES = json.load(open(f"{E}/fits/NGC4147_yingiso/setup.json"))["ages"]       # his 41 ages, 8-16 Gyr in 0.2

# fit -> (boxes.csv cluster, production fit dir, overrides, runs file, age-limits file)
FITS = {
    "NGC4147_W": ("NGC4147", "NGC4147", {}, None, None),
    "NGC4147_yingiso": ("NGC4147", "NGC4147_yingiso", {}, None, None),
    "NGC5053_W": ("NGC5053", "NGC5053", {}, None, None),
    "NGC5466_W": ("NGC5466", "NGC5466", {}, None, None),
    "M30_W": ("M30", "M30", {}, None, None),
    "M55_W": ("M55", "M55", {}, None, None),
    "M55A_W": ("M55", "M55", {"iso": f"{GC}/iso_m55aw1000/{{run}}/isos/isochrones_example.txt"},
               f"{L}/fits/M55A_W.runs", f"{L}/fits/M55A_W.age_limits.json"),
    "M30_yingiso": ("M30", "M30", {"iso": f"{E}/iso_ying/M30/{{run}}/ying_cmd.{{run}}", "iso_format": "dsep",
                                   "ages": YING_AGES}, f"{L}/fits/M30_yingiso.runs", f"{E}/iso_ying/M30/age_limits_ying.json"),
    "M55_yingiso": ("M55", "M55", {"iso": f"{E}/iso_ying/M55/{{run}}/ying_cmd.{{run}}", "iso_format": "dsep",
                                   "ages": YING_AGES}, f"{L}/fits/M55_yingiso.runs", f"{E}/iso_ying/M55/age_limits_ying.json"),
    # 2026-12-14: one-change pairs for the remaining two clusters with usable Zenodo isochrones (NGC 6362's are defective)
    **{f"{c}_yingiso": (c, c, {"iso": f"{E}/iso_ying/{c}/{{run}}/ying_cmd.{{run}}", "iso_format": "dsep", "ages": YING_AGES},
                        f"{L}/fits/{c}_yingiso.runs", f"{E}/iso_ying/{c}/age_limits_ying.json") for c in ("NGC5053", "NGC5466")},
    # 2026-12-14: real DSEP4 (Monte Carlo on) isochrones of the same 1000 W var sets (ying8_W14v7/d4mc, built by the
    # campaign into /dartfs-hpc/scratch/f007058/ying8_d4mc/<CL>/iso): the W-vs-DSEP4 one-change pairs. Same ages (8-17 Gyr).
    **{f"{c}_D4": (b, b, {"iso": f"/dartfs-hpc/scratch/f007058/ying8_d4mc/{c}/iso/{{run}}/isos/isochrones_example.txt",
                          "iso_format": "mist"}, f"{L}/fits/{c}_D4.runs", f"{L}/fits/{c}_D4.age_limits.json")
       for c, b in (("M30", "M30"), ("M55A", "M55"), ("NGC4147", "NGC4147"), ("NGC5466", "NGC5466"))},
}


def nodes(lo, hi, step):
    """Outward-rounded [lo, hi] on multiples of step."""
    return math.floor(lo / step + 1e-6) * step, math.ceil(hi / step - 1e-6) * step


def grids(cl, old):
    b = pd.read_csv(f"{E}/lit_boxes/boxes.csv")
    r = b[b.cluster == cl].iloc[0]
    o_dm = (old["dm_grid"][0], old["dm_grid"][0] + 0.01 * round((old["dm_grid"][1] - old["dm_grid"][0]) / 0.01 - 0.5))
    o_e = (old["ebv_grid"][0], old["ebv_grid"][0] + 0.01 * round((old["ebv_grid"][1] - old["ebv_grid"][0]) / 0.01 - 0.5))
    d0, d1 = nodes(min(o_dm[0], r.grid4_mu606_lo), max(o_dm[1], r.grid4_mu606_hi), 0.01)
    e0, e1 = nodes(min(o_e[0], max(r.grid4_E68_lo, 0.0)), max(o_e[1], r.grid4_E68_hi), 0.01)
    e0 = max(e0, 0.0)
    return ([round(d0, 2), round(d1 + 0.005, 3), 0.01], [round(e0, 2), round(e1 + 0.0025, 4), 0.01],
            [round(e0, 2), round(e1 + 0.0005, 4), 0.001], o_dm, o_e)


def main():
    for fit in sys.argv[1:]:
        cl, prod, over, runs, lim = FITS[fit]
        old = json.load(open(f"{E}/fits/{prod}/setup.json"))
        dm, ebv, ref, o_dm, o_e = grids(cl, old)
        s = dict(old, **over, name=fit.split("_")[0], dm_grid=dm, ebv_grid=ebv)
        O = f"{L}/fits/{fit}"
        os.makedirs(f"{O}/refine", exist_ok=True)
        os.makedirs(f"{O}/logs", exist_ok=True)
        p = f"{O}/setup.json"
        if os.path.exists(p):
            cur = json.load(open(p))
            assert cur["dm_grid"] == dm and cur["ebv_grid"] == ebv, f"{fit}: existing setup has other grids"
        else:
            json.dump(s, open(p, "w"), indent=1)
        json.dump({"ebv_grid": ref}, open(f"{O}/refine/setup_override.json", "w"))
        if not os.path.lexists(f"{O}/code"):
            os.symlink(CODE, f"{O}/code")
        src_runs = runs or f"{E}/fits/{prod}/runs_all.txt"
        src_lim = lim or f"{E}/fits/{prod}/age_limits.json"
        if not os.path.exists(f"{O}/runs.txt"):
            open(f"{O}/runs.txt", "w").write(open(src_runs).read())
        if not os.path.exists(f"{O}/age_limits.json"):
            open(f"{O}/age_limits.json", "w").write(open(src_lim).read())
        n = len(open(f"{O}/runs.txt").read().split())
        nd = round((dm[1] - dm[0]) / 0.01 - 0.5) + 1
        ne = round((ebv[1] - ebv[0]) / 0.01 - 0.5) + 1
        no = (round((o_dm[1] - o_dm[0]) / 0.01) + 1) * (round((o_e[1] - o_e[0]) / 0.01) + 1)
        print(f"{fit}: dm {dm} E {ebv} refine E {ref}; {nd}x{ne} = {nd * ne} cells per (run, age) "
              f"(production {o_dm[0]:.2f}-{o_dm[1]:.2f} x {o_e[0]:.2f}-{o_e[1]:.2f} = {no}); runs {n}")


if __name__ == "__main__":
    main()
