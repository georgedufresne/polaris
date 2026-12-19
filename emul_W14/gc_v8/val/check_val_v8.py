#!/usr/bin/env python3
"""Validation of gen_gc_iso_v8.py's two invert() changes (2026-12-19): the 15 M30 sets with broken e8 blocks + 5 good
sets, generated at z-factor 1.121 (as the agehead_v8 test) into val/iso_m30w1000, compared block by block with
compare/agehead_v8/iso_e8/<run>/isos/isochrones_bottomfix.txt (W ext + v8 through the unmodified generator, bottom
plateau removed by fix_bottom.py):
  - every block that was NOT broken must have identical EEP, age and mass columns (the inversion, where the guard acts)
    and flow outputs within 1e-4 of the reference. Byte identity holds only on the same CPU type: the first run of this
    check (2026-12-19 13:52) found all 9 sets generated on t-nodes byte-identical, and the 11 on s/q-nodes differing by
    at most 6e-5 (he_core_mass), 4e-5 dex (log L), 5e-6 dex (log Teff), with identical EEPs and masses;
  - every broken block must now pass: starts at EEP <= 260, >= 90 % of its neighbours' rows, log L <= 5, finite.
    check_val_v8.py -> exit 0 if both hold; one line per set + summary"""
import sys
from collections import OrderedDict
import numpy as np
A = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/agehead_v8"
V = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8/val"
br = set()
for l in open(f"{A}/check_blocks.txt"):
    p = l.split()
    if len(p) > 3 and p[0] == "e8" and p[3] == "Gyr:":
        br.add((int(p[1]), round(float(p[2]), 1)))


def blocks(path):
    out = OrderedDict()
    for s in open(path):
        if s.startswith("#") or not s.strip():
            continue
        out.setdefault(round(float(s.split()[1]) / 1e9, 1), []).append(s)
    return out


ok_all, n_same, n_rep, n_fail, n_noise, dmax = True, 0, 0, 0, 0, 0.0
for r in [int(x) for x in open(f"{V}/runs_val.txt").read().split()]:
    old = blocks(f"{A}/iso_e8/{r}/isos/isochrones_bottomfix.txt")
    new = blocks(f"{V}/iso_m30w1000/{r}/isos/isochrones_example.txt")
    msg = []
    if list(old) != list(new):
        msg.append(f"ages differ ({len(old)} vs {len(new)})")
    ages = list(new)
    for k, age in enumerate(ages):
        if (r, age) in br:
            a = np.array([s.split() for s in new[age]], float)
            nb = [len(new[ages[j]]) for j in range(max(0, k - 2), min(len(ages), k + 3)) if j != k]
            good = a[0, 0] <= 260 and len(a) >= 0.9 * np.median(nb) and a[:, 7].max() <= 5 and np.isfinite(a).all()
            n_rep += good; n_fail += not good
            if not good:
                msg.append(f"{age} still broken: EEP {a[0, 0]:.0f}, {len(a)} rows vs {np.median(nb):.0f}, log L max {a[:, 7].max():.1f}")
            else:
                msg.append(f"{age} repaired ({len(old.get(age, []))} -> {len(a)} rows, EEP {a[0, 0]:.0f})")
        elif new[age] == old.get(age):
            n_same += 1
        else:
            a = np.array([x.split() for x in new[age]], float); b = np.array([x.split() for x in old.get(age, [])], float)
            if a.shape == b.shape and np.array_equal(a[:, :3], b[:, :3]) and np.abs(a[:, 3:] - b[:, 3:]).max() < 1e-4:
                n_noise += 1; dmax = max(dmax, float(np.abs(a[:, 3:] - b[:, 3:]).max()))
            else:
                msg.append(f"{age} CHANGED (not a broken block)")
    bad = any("CHANGED" in m or "still broken" in m or "differ" in m for m in msg)
    ok_all &= not bad
    print(f"{r}: {'FAIL ' if bad else 'ok   '}" + "; ".join(msg))
print(f"check_val_v8: {n_same} good blocks byte-identical + {n_noise} with identical EEP/mass and flow outputs within {dmax:.1e} (CPU type), {n_rep} broken blocks repaired, {n_fail} still broken -> {'PASS' if ok_all else 'FAIL'}")
sys.exit(0 if ok_all else 1)
