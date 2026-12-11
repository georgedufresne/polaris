#!/usr/bin/env python3
"""Our current sCMD ages, read from the fit directories exactly as ../../age_table.py does (functions copied, not
imported), plus the posterior mu606 (dm), E68 (ebv) and [Fe/H] from the same posterior_summary.csv.
    our_fits.py -> ../S2_our_fits.json"""
import json
import os
import re

import pandas as pd

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
E = f"{B}/ying8_W14v7"


def post(grid, variant):
    """(mean, sd) of the age posterior, or None if not there yet.  (copied from age_table.py)"""
    f = f"{grid}/posterior_{variant}/posterior_summary.csv"
    if not os.path.exists(f):
        return None
    t = pd.read_csv(f).set_index("parameter")
    return float(t.loc["age", "mean"]), float(t.loc["age", "std"])


def post_par(grid, variant, par):
    """(mean, sd) of another posterior parameter from the same file (added here)."""
    f = f"{grid}/posterior_{variant}/posterior_summary.csv"
    if not os.path.exists(f):
        return None
    t = pd.read_csv(f).set_index("parameter")
    return float(t.loc[par, "mean"]), float(t.loc[par, "std"])


def nsets(grid):
    """(copied from age_table.py)"""
    f = f"{grid}/runs.txt"
    return sum(1 for _ in open(f)) if os.path.exists(f) else None


def ngc6791():
    """(copied from age_table.py) OG, New and W v1.4 from the six-way comparison (strict rule only)."""
    s = open("/dartfs-hpc/scratch/f007058/scmd_6way_comparison.txt").read()
    age = re.search(r"^Age \(Gyr\)\s+(.*)$", s, re.M).group(1)
    vals = re.findall(r"([\d.]+) \+/- ([\d.]+)", age)          # OG, New, Emul, W, W14, W14feh
    kept = dict(re.findall(r"^(\w+)\s+[\d,]+\s+(\d+)\s+[\d.]+\s", s, re.M))
    return {"OG": (vals[0], kept["OG"]), "New": (vals[1], kept["New"]), "W14feh": (vals[5], kept["W14feh"])}


# (cluster, [Fe/H] prior, model label, grid dir, strict variant)  -- same rows as age_table.py
ROWS = [
    ("M15", "-2.27", "DSEP4, Monte Carlo on", f"{B}/m15_final_mc_refined", "strict_yingbox"),
    ("M15", "-2.27", "W v1.4", f"{B}/m15_final_W14v7_1000_refined", "strict_yingbox"),
    ("M30", "-2.31", "W v1.4", f"{E}/fits/M30_refined", "strict"),
    ("M55", "-1.90", "W v1.4", f"{E}/fits/M55_refined", "strict"),
    ("NGC 4147", "-1.82", "W v1.4", f"{E}/fits/NGC4147_refined", "strict"),
    ("NGC 4147", "-1.82", "Ying's isochrones, our pipeline", f"{E}/fits/NGC4147_yingiso_refined", "strict"),
    ("NGC 5053", "-2.25", "W v1.4", f"{E}/fits/NGC5053_refined", "strict"),
    ("NGC 5466", "-2.00", "W v1.4", f"{E}/fits/NGC5466_refined", "strict"),
    ("47 Tuc", "-0.77", "DSEP4, Monte Carlo on", f"{B}/tuc_final_mc_refined", "strict_D17"),
    ("47 Tuc", "-0.77", "W v1.4", f"{B}/tuc_final_W14v7_refined", "strict_D17"),
    ("NGC 6362", "-1.08", "W v1.4", f"{E}/fits/NGC6362_refined", "strict"),
]
# also the M15 fit with Ying's isochrones (CONTEXT table; not in age_table.py), whole grid
EXTRA = [("M15", "-2.27", "Ying's isochrones, our pipeline", f"{B}/m15_final_yingiso_refined", "strict")]

out = []
for cl, feh, model, g, sv in ROWS + EXTRA:
    out.append(dict(cluster=cl, feh_prior=feh, model=model, grid=g, variant=sv, nsets=nsets(g),
                    age=post(g, sv), feh=post_par(g, sv, "feh"), dm=post_par(g, sv, "dm"),
                    ebv=post_par(g, sv, "ebv"), in_age_table_py=(cl, model, g) in [(r[0], r[2], r[3]) for r in ROWS]))
g6791 = ngc6791()
for lab, key in (("OG isochrones", "OG"), ("DSEP3 (dsepX_fixed), physics on", "New"), ("W v1.4", "W14feh")):
    (m, s), k = g6791[key]
    out.append(dict(cluster="NGC 6791", model=lab, nsets=int(k), age=(float(m), float(s)), mock=True,
                    grid="/dartfs-hpc/scratch/f007058/scmd_6way_comparison.txt", variant="strict",
                    note="fit of the DSEP 8.3 Gyr mock CMD (mock-recovery test), not of the real stars"))
dst = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "S2_our_fits.json")
json.dump(out, open(dst, "w"), indent=1)
for r in out:
    print(r["cluster"], "|", r["model"], r["nsets"], "|", r["age"], "| feh", r.get("feh"), "| dm", r.get("dm"), "| E", r.get("ebv"))
