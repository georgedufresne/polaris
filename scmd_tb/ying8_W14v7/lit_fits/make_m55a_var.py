#!/usr/bin/env python3
"""M55 var files with the [alpha/Fe] prior of Ying et al. 2025 Table 4, N(0.40, 0.10) (Rain et al. 2019; supported by
Carretta et al. 2010 +0.42 and APOGEE DR16 +0.37, lit_boxes/L3_M55.md Part E), instead of the N(0.20, 0.10) his Zenodo var
files were drawn from (audit F28). Paired with the production M55 sets: every run keeps all its other inputs and gets
alphafe + 0.2. His draws are N(0.2, 0.1) snapped to the 0.2-dex grid, so the shift gives exactly N(0.4, 0.1) on the same
grid; the 3 runs at 0.6 would go to 0.8 and are capped at 0.6 (W/DSEP opacity grid top used so far).
    make_m55a_var.py   -> emul_W14/gc_v7/m55a_1000/var/varfeh-190.<run>, emul_W14/gc_v7/runs_m55aw1000.txt"""
import collections
import glob
import os

G = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
src, dst = f"{G}/m55_1000/var", f"{G}/m55a_1000/var"
os.makedirs(dst, exist_ok=True)
before, after = collections.Counter(), collections.Counter()
files = sorted(glob.glob(f"{src}/varfeh-190.*"))
for f in files:
    lines = open(f).read().splitlines()
    assert lines[2].split()[1] == "alphafe", (f, lines[2])
    a = float(lines[2].split()[0])
    b = min(round(a + 0.2, 6), 0.6)
    before[round(a, 2)] += 1
    after[round(b, 2)] += 1
    lines[2] = f"{b:9.6f}     alphafe"
    open(f"{dst}/{os.path.basename(f)}", "w").write("\n".join(lines) + "\n")
runs = [l.strip() for l in open(f"{G}/runs_m55w1000.txt") if l.strip()]
assert len(runs) == len(files), (len(runs), len(files))
open(f"{G}/runs_m55aw1000.txt", "w").write("".join(f"{r}\n" for r in runs))
print(f"{len(files)} var files; [alpha/Fe] before {dict(sorted(before.items()))} after {dict(sorted(after.items()))}")
