#!/usr/bin/env python3
"""Summary of the test set (2026-12-02): track outcomes per set (tracks/<set>/status/*.txt) and isochrone checks per set
(iso/<set>/checks.json, plus EEP gaps from the isochrone files): -> summary.csv and summary.txt.
    summarize.py"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

E = "/dartfs-hpc/scratch/f007058/emul_W14/testset_d4"
sys.path.insert(0, E)
import build_iso as b                                    # noqa: E402

P = pd.read_csv(f"{E}/params.csv").set_index("set")
masses = [int(x) for x in open(f"{E}/masses.txt").read().split()]
rows = []
for s in P.index:
    st = {}
    for f in glob.glob(f"{E}/tracks/{s}/status/*.txt"):
        t = dict(kv.split("=") for kv in open(f).read().split()[1:])
        st[int(os.path.basename(f)[:-4])] = t
    kept = [t["kept"] for t in st.values()]
    empty = [m for m, t in st.items() if int(t["lines"]) == 0]
    r = dict(set=s, FeH=P.FeH[s], afe=P.alphafe[s], Y=P.Y[s], KTTAU=P.KTTAU[s], tracks_run=len(st),
             missing=len(set(masses) - set(st)), no_track=len(empty), massdep=sum(k in ("massdep", "standard_partial") for k in kept),
             tip_crash=kept.count("standard_tip"), empty_masses=" ".join(map(str, sorted(empty))))
    cj = f"{E}/iso/{s}/checks.json"
    if os.path.exists(cj):
        c = json.load(open(cj))
        ages = c["ages"]
        iso = b.read_iso(f"{E}/iso/{s}/isochrones.txt")
        gaps = [int(np.sum(np.diff(d["EEP"]) > 1)) for _, d in sorted(iso.items())]
        r.update(iso_ages=len(ages), pts_min=min(a["npts"] for a in ages), pts_max=max(a["npts"] for a in ages),
                 failing_ages=sum(not (a["mass_monotonic"] and a["reaches_rgb"]) for a in ages),
                 ages_with_gaps=sum(g > 0 for g in gaps), max_gaps=max(gaps), mass_min_14=ages[-1]["mass_min"],
                 holes_dropped=len(c["dropped_holes"]), vlm=c["very_low_mass_limit"])
    rows.append(r)
d = pd.DataFrame(rows)
d.to_csv(f"{E}/summary.csv", index=False)
with open(f"{E}/summary.txt", "w") as fh:
    fh.write(f"tracks: {int(d.tracks_run.sum())} run of {len(masses) * len(d)}; no track {int(d.no_track.sum())}; "
             f"needed the mass-dependent seed {int(d.massdep.sum())}; kept at the helium flash {int(d.tip_crash.sum())}\n")
    if "iso_ages" in d:
        ok = d.iso_ages.notna()
        fh.write(f"isochrones: {int(ok.sum())} sets built; points per age {int(d.pts_min.min())}-{int(d.pts_max.max())}; "
                 f"sets with a failing age {int((d.failing_ages > 0).sum())}; sets with EEP gaps {int((d.ages_with_gaps > 0).sum())}\n")
    fh.write(d.to_string(index=False) + "\n")
print(open(f"{E}/summary.txt").read()[:3000])
