import os, sys, time
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import scmd4m as B, fit4m as F
s, ctx = B.load(sys.argv[1]); big = B.Big(ctx)
c = pd.read_csv(sys.argv[2]); r0 = int(sys.argv[3])
for r in c[(c.run == r0) & c.age.isin([11.0, 12.4, 15.0])].itertuples():
    print(F.unit(big, s, int(r.run), float(r.age), float(r.mu0), float(r.e0)), "ks_nobs", r.ks_nobs, flush=True)
