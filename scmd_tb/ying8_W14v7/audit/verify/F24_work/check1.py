import pandas as pd, numpy as np, os, random, datetime
C="/dartfs-hpc/rc/lab/C/ChaboyerB/Catherine/47Tuc"
d=pd.read_csv("../../A8_work/tuc_outchi2_2dks.csv")
print(len(d), d.mc_num.nunique(), d.mc_num.min(), d.mc_num.max())
print("dm range", d.dm.min(), d.dm.max(), "red range", d.red.min(), d.red.max(), "chi2 range", d.chi2.min(), d.chi2.max())
na=d.groupby("mc_num").age.nunique(); print("runs with 51 ages", (na==51).sum(), ">=50", (na>=50).sum(), "ages per run hist", na.value_counts().sort_index().to_dict())
# spot check 300 files against csv
names=os.listdir(C+"/outchi2"); random.seed(1); s=random.sample(names,300); bad=0; mt=[]
dd=d.set_index(["age","mc_num"])
for n in s:
    L=open(C+"/outchi2/"+n).read().split(); a=int(n[6:11]); m=int(n[-5:])
    r=dd.loc[(a,m)]
    if not (abs(r.chi2-float(L[3]))<1e-12 and abs(r.dm-float(L[1]))<1e-12): bad+=1
    mt.append(os.path.getmtime(C+"/outchi2/"+n))
print("mismatch",bad,"mtime range",datetime.datetime.fromtimestamp(min(mt)),datetime.datetime.fromtimestamp(max(mt)))
# which mc ranges / order  (runlauncher splits ages)
print("mc decile counts", np.histogram(d.mc_num.unique(), bins=range(10000,20001,1000))[0])
# missing list vs outchi2
miss=set(int(x) for x in open(C+"/utiles/missing_mc_numbers.txt").read().split())
print("missing list n", len(miss), "min max", min(miss), max(miss))
