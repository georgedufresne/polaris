#!/usr/bin/env python3
"""units.txt: the (set, mass) tracks of the test set, longest first (expected DSEP4 time per mass from the 47 Tuc
Monte Carlo-on grid's logs: about 15-18 min at 0.4-0.9 Msun, 9-13 min at 1.0-2.0, 3-4 min at 0.2 and 2.4), so the
array ends together. Masses (Msun x 1000), 80 per set: 200-480 in 40, 500-980 in 20, 1000-1600 in 25, 1650-2400 in 50,
2500-3000 in 100 -- dense where turn-off masses of 1-14 Gyr isochrones lie (about 0.7-2.3 Msun over [Fe/H] -2.5..+0.45).
    make_units.py"""
import numpy as np
E = "/dartfs-hpc/scratch/f007058/emul_W14/testset_d4"
M = list(range(200, 481, 40)) + list(range(500, 981, 20)) + list(range(1000, 1601, 25)) + list(range(1650, 2401, 50)) \
    + list(range(2500, 3001, 100))
cost = lambda m: np.interp(m, [200, 400, 600, 800, 1000, 1200, 2000, 2400, 3000], [4.4, 15.2, 18.2, 15.9, 12.7, 8.7, 9.0, 3.0, 1.0])
sets = range(30000, 30100)
units = sorted(((s, m) for s in sets for m in M), key=lambda u: (-cost(u[1]), u[0]))
open(f"{E}/masses.txt", "w").write("\n".join(map(str, M)) + "\n")
open(f"{E}/units.txt", "w").write("".join(f"{s} {m}\n" for s, m in units))
print(f"{len(M)} masses x {len(sets)} sets = {len(units)} units; expected {sum(cost(m) for _, m in units) / 60:.0f} CPU-h")
