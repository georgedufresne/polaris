"""A1 audit: compare scmd_tb/literature/milone2012_binary_fractions.csv with Table 2 of arXiv:1111.0552v1
(pdftotext -layout of the arXiv PDF, A1_pdf/m12.txt). Prints every mismatch and the clusters missing from the csv."""
import re, sys
import pandas as pd

txt, csv = sys.argv[1], sys.argv[2]
V = r"(—|-?\d+\.\d+±\d+\.\d+)"
pat = re.compile(rf"^\s*(?P<head>.*?)\s*(?P<region>rC sample|rC−HM sample|roHM sample|WFC field)\s+{V}\s+{V}\s+{V}\s+{V}\s*$")
lines = open(txt, encoding="utf-8").read().splitlines()
start = next(i for i, l in enumerate(lines) if l.strip().startswith("Table 2. Fraction of binaries"))
rows, cl = [], None
for l in lines[start:start + 400]:
    m = pat.match(l)
    if not m:
        continue
    head, region = m["head"].strip(), m["region"]
    if region == "rC sample":
        cl = re.sub(r"\s+", " ", head)
    rmin = float(re.search(r"Rmin\s*=\s*(\d+\.\d+)", head).group(1)) if region == "WFC field" else None
    r = dict(cluster=cl, region=region, rmin=rmin)
    for k, s in zip(["f_q05", "f_q06", "f_q07", "f_tot"], m.groups()[2:]):
        r[k], r[k + "_err"] = (None, None) if s == "—" else tuple(float(x) for x in s.split("±"))
    rows.append(r)
a = pd.DataFrame(rows)
a["cluster"] = a.cluster.str.replace(r"^E3$", "E 3", regex=True)
b = pd.read_csv(csv)
print(f"arXiv Table 2: {a.cluster.nunique()} clusters, {len(a)} rows; csv: {b.cluster.nunique()} clusters, {len(b)} rows")
print("in arXiv but not csv:", sorted(set(a.cluster) - set(b.cluster)))
print("in csv but not arXiv:", sorted(set(b.cluster) - set(a.cluster)))
m = a.merge(b, on=["cluster", "region"], suffixes=("_ax", "_csv"))
nbad = 0
for k in ["rmin", "f_q05", "f_q05_err", "f_q06", "f_q06_err", "f_q07", "f_q07_err", "f_tot", "f_tot_err"]:
    x, y = m[k + "_ax"], m[k + "_csv"]
    bad = ~((x.isna() & y.isna()) | ((x - y).abs() < 1e-9))
    for _, r in m[bad].iterrows():
        nbad += 1
        print("MISMATCH", r.cluster, r.region, k, r[k + "_ax"], r[k + "_csv"])
print("mismatches:", nbad, "of", len(m), "rows compared")
# f_tot = 2 f(q>0.5)?
w = a[a.f_q05.notna()]
d = (w.f_tot - 2 * w.f_q05).abs()
print("rows with f_tot != 2 f(q>0.5) (|diff| > 0.0015):")
print(w[d > 0.0015][["cluster", "region", "f_q05", "f_tot"]].to_string(index=False))
sel = ["NGC 104", "NGC 4147", "NGC 5053", "NGC 5466", "NGC 6362", "NGC 6809", "NGC 7078", "NGC 7089", "NGC 7099", "NGC 6341", "NGC 3201"]
print(a[a.cluster.isin(sel)].to_string(index=False))
