import sys, pickle, time; sys.path.insert(0, '.')
from f10lib import *
P = "/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10/28244/isos/isochrones_example.txt"
ages = [float(a) for a in sys.argv[1].split(',')]
MUS = [13.22, 13.26, 13.30, 13.34, 13.38]; ES = [0.16, 0.18, 0.20, 0.22, 0.24]
cols = ["initial_mass", "Gaia_G_EDR3", "Gaia_BP_EDR3", "Gaia_RP_EDR3"]
out = {}; t = time.time()
for a in ages:
    for mu in MUS:
        for E in ES:
            d = iso(P, a, mu, E); out[(a, mu, E)] = d
print(len(out), time.time() - t)
pickle.dump(out, open(f"isocache_{sys.argv[2]}.pkl", "wb"))
