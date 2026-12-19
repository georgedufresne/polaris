#!/usr/bin/env python3
"""Validation of gen_v8.py: variant b7 (interim flow + age head v7 through the new package) must reproduce the production
W isochrone file of set 20814 (emul_W14/gc_v7/iso_m30w1000) number for number. Exit 1 otherwise.
    check_val.py"""
import sys
import numpy as np
a = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/compare/agehead_v8/iso_val/20814/isos/isochrones_example.txt"
b = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/iso_m30w1000/20814/isos/isochrones_example.txt"
A, B = np.loadtxt(a), np.loadtxt(b)
same = A.shape == B.shape and np.array_equal(A, B)
d = np.nanmax(np.abs(A - B)) if A.shape == B.shape else np.inf
print(f"check_val: b7 vs production set 20814: shapes {A.shape} {B.shape}, identical {same}, max |diff| {d:.3e}")
sys.exit(0 if same or d < 1e-10 else 1)
