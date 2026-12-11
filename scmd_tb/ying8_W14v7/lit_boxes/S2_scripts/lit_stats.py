"""Per-cluster summary of the literature ages in ../lit_ages.csv: absolute, independent (not relative-scaled, not a
compilation), numeric ages; median, range, and where Ying's 2D KS and our fits fall.  -> stdout"""
import csv, os, statistics as st
L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lit_ages.csv")
rows = list(csv.DictReader(open(L)))
for cl in ["M15", "M30", "M55", "NGC 4147", "NGC 5053", "NGC 5466", "47 Tuc", "NGC 6362", "NGC 6791"]:
    R = [r for r in rows if r["cluster"] == cl]
    lit = [r for r in R if r["group"] == "lit" and r["age"] not in ("", "None") and r["absolute_relative"] not in
           ("compilation", "relative (scaled)") and r["in_png"] == "True"]
    a = sorted(float(r["age"]) for r in lit)
    a10 = sorted(float(r["age"]) for r in lit if int(r["year"]) >= 2010)
    own = [(r["short_ref"] + ":" + r["method"][:22], float(r["age"])) for r in R if r["group"] in ("ying", "ours", "ours_paper")]
    q = lambda x: f"{sum(v < x for v in a)}/{len(a)} below"
    print(f"{cl}: n={len(a)} median {st.median(a):.2f} range {a[0]:.2f}-{a[-1]:.2f}; IQR {a[len(a)//4]:.2f}-{a[(3*len(a))//4]:.2f}; "
          f"since 2010 n={len(a10)} median {st.median(a10):.2f} mean {st.mean(a10):.2f} sd {st.pstdev(a10):.2f}")
    for k, v in own:
        print(f"    {k:60s} {v:6.2f}  ({q(v)})")
