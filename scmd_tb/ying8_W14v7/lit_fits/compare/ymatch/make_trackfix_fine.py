#!/usr/bin/env python3
"""The trackfix.py isochrones (pyeep above the turnoff, main sequence rebuilt from the tracks with PCHIP in mass; "medm":
0.60-0.69 Msun from the reruns without the low-mass physics switch) on the common age grid of goodmodel.py, written to
trackfix_fine/<variant>.<run> (dsep format, M30_D4F colour table). Only the age list differs from trackfix.py.
    make_trackfix_fine.py RUN"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(f"{HERE}/trackfix.py").read().split("rec = []")[0]
src = src.replace("AGES = (12.0, 13.0, 14.0, 15.0, 16.0, 17.0)", "AGES = (11.6, 12.0, 12.4, 12.8, 13.2, 13.6, 14.0, 15.0, 16.0)")
src = src.replace('os.makedirs(f"{HERE}/trackfix", exist_ok=True)', 'os.makedirs(f"{HERE}/trackfix_fine", exist_ok=True)')
src = src.replace('write(f"{HERE}/trackfix/{k}.{run}", b)', 'write(f"{HERE}/trackfix_fine/{k}.{run}", b)')
assert "trackfix_fine" in src and "11.6" in src
exec(compile(src, "trackfix.py", "exec"))
print("written", run, sorted(B))
