import os, random, datetime, pandas as pd
P = "/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/NGC5053/outchi2/"
d = pd.read_csv("/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/NGC5053/utiles/NGC5053_chi2_2dKS.csv")
d = d.set_index(["mc_num", "age"])
files = os.listdir(P); random.seed(1); s = random.sample(files, 300)
same = 0; mt = []
for f in s:
    L = open(P + f).read().split()
    age, dm, red, ks, mc = int(L[0]), float(L[1]), float(L[2]), float(L[3]), int(f[-5:])
    r = d.loc[(mc, age)]
    r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
    same += abs(r.chi2 - ks) < 1e-12 and abs(r.dm - dm) < 1e-12
    mt.append(os.path.getmtime(P + f))
print(f"files {len(files)}; sampled 300; identical to CSV: {same}")
print("mtime range:", datetime.datetime.fromtimestamp(min(mt)), "-", datetime.datetime.fromtimestamp(max(mt)))
