import glob, numpy as np, pandas as pd
out=[]
for f in sorted(glob.glob("seedtest_*.csv")):
    d=pd.read_csv(f); k=d.key[0]; m0,s0=d.null_mean[0],d.null_sd[0]; crn=20261025
    r={"key":k,"null_mean":m0,"null_sd":s0}
    for t in "AB":
        x=d[d.test==t]; c=x[x.seed==crn].ks.iloc[0]; o=x[x.seed!=crn].ks
        r[f"{t}_crn"]=c; r[f"{t}_other_mean"]=o.mean(); r[f"{t}_other_seedsd"]=o.std()
        r[f"{t}_shift_nullsd"]=(o.mean()-c)/s0; r[f"{t}_shift_se"]=o.std()/np.sqrt(len(o))/s0
        r[f"{t}_crn_rank_frac"]=(o<c).mean()
    if "ks_grid" in d: r["A_replay_ok"]=np.isclose(d[(d.test=="A")&(d.seed==crn)].ks.iloc[0], d[d.test=="A"].ks_grid.iloc[0], atol=1e-6)
    c=d[d.test=="C"]; r["C_reopt_mean"]=c.ks.mean(); r["C_reopt_min_minus_crn_nullsd"]=(c.ks.mean()-r["A_crn"])/s0
    r["C_gain_nullsd"]=((c.ks_start-c.ks).mean())/s0; r["C_vals"]=" ".join(f"{v:.4f}" for v in c.ks)
    D=d[d.test=="D"]; sh=[]
    for (run,age),g in D.groupby(["run","age"]):
        cc=g[g.seed==crn].ks.iloc[0]; sh.append((g[g.seed!=crn].ks.mean()-cc)/s0)
    r["D_ncells"]=len(sh); r["D_shift_nullsd_mean"]=np.mean(sh); r["D_shift_list"]=" ".join(f"{v:+.2f}" for v in sh)
    out.append(r)
o=pd.DataFrame(out); pd.set_option("display.width",250); pd.set_option("display.max_columns",40)
print(o.T.to_string()); o.to_csv("seedtest_summary.csv",index=False)
