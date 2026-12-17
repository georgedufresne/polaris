"""BCVAL2 step 5: per-cluster RGB-TO residuals for all clusters under a given cut set -> CSV.
usage: python -I summary.py OUTNAME [key=val ...]  (cuts as rstats.BASE; regs_a=RGB1,RGB2 regs_b=TO)"""
import glob, json, os, sys
sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/v2/work")
import numpy as np, pandas as pd, rstats
name = sys.argv[1]; kw = {}; ra, rb = ("RGB1", "RGB2"), ("TO",)
for a in sys.argv[2:]:
    k, v = a.split("=")
    if k == "regs_a": ra = tuple(v.split(","))
    elif k == "regs_b": rb = tuple(v.split(","))
    elif k == "wflag": kw[k] = v
    else: kw[k] = float(v)
rows = []
for f in sorted(glob.glob(f"{rstats.STARS}/*.json")):
    n = os.path.basename(f)[:-5]
    d, m = rstats.load(n)
    s = rstats.select(d, **kw)
    st = rstats.region_stats(s, ra, rb)
    row = dict(ngc=n, feh=m["feh"], ebv=m["ebv"], mTO=m["mTO"], nA=st["p_mist"]["nA"], nB=st["p_mist"]["nB"])
    for t, v in st.items():
        row[t[2:]] = v["AB"]; row["e_" + t[2:]] = v["eAB"]
    # GCT's own Sirianni ground colour minus Stetson, RGB-TO (V-I space)
    xa = s[s.region.isin(ra)]; xb = s[s.region.isin(rb)]
    if len(xa) > 4 and len(xb) > 4:
        ga = xa.VIg - xa.VI; gb = xb.VIg - xb.VI
        ga = ga[rstats.clipmask(ga.values)]; gb = gb[rstats.clipmask(gb.values)]
        row["gct_vi"] = ga.mean() - gb.mean()
    rows.append(row)
df = pd.DataFrame(rows)
os.makedirs(f"{rstats.STARS}/../summ", exist_ok=True)
df.to_csv(f"{rstats.STARS}/../summ/{name}.csv", index=False, float_format="%.5f")
pd.set_option("display.width", 250); pd.set_option("display.precision", 4); pd.set_option("display.max_rows", 200)
print(df.sort_values("feh").to_string(index=False))
