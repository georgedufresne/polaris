"""Mean [X/Fe] of M55 stars in Meszaros+2020 (VizieR J/MNRAS/492/1641/table2). Usage: python -I meszaros_m55.py <tsv>"""
import sys, numpy as np
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if not l.startswith("#") and l.strip()]
hdr = rows[0]; data = [r for r in rows[3:] if len(r) == len(hdr) and r[hdr.index("Cluster")].strip() == "M55"]
print("N stars", len(data))
def col(name, lim=None):
    v = []
    for r in data:
        s = r[hdr.index(name)].strip()
        if not s: continue
        if lim is not None:
            L = r[hdr.index(lim)].strip()
            if L in ("", "0"): continue   # keep only stars with >=1 line measured (limit flag meaning: number of lines)
        v.append(float(s))
    return np.array(v)
for el, lim in [("[Fe/H]", None), ("[O/Fe]", "limitO"), ("[Mg/Fe]", "limitMg"), ("[Si/Fe]", "limitSi"), ("[Ca/Fe]", "limitCa"), ("[Al/Fe]", "limitAl")]:
    a = col(el); b = col(el, lim) if lim else a
    print("%-8s all N=%3d mean %+.3f median %+.3f sd %.3f | with lines N=%3d mean %+.3f sd %.3f" % (el, a.size, a.mean(), np.median(a), a.std(), b.size, b.mean() if b.size else np.nan, b.std() if b.size else np.nan))
mg, si, ca = col("[Mg/Fe]"), col("[Si/Fe]"), col("[Ca/Fe]")
print("mean of element means (Mg, Si, Ca): %+.3f" % np.mean([mg.mean(), si.mean(), ca.mean()]))
