"""lit_ages.json: {"rows": [...csv fields...], "pngs": [...], "bibliography": {...}} from ../lit_ages.csv."""
import csv, glob, importlib.util, json, os
LB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
spec = importlib.util.spec_from_file_location("lat", os.path.join(LB, "lit_ages_table.py"))
lat = importlib.util.module_from_spec(spec); spec.loader.exec_module(lat)
rows = list(csv.DictReader(open(os.path.join(LB, "lit_ages.csv"))))
def conv(r):
    o = dict(r)
    for k in ("age", "feh"):
        o[k] = None if r[k] in ("", "None") else float(r[k])
    for k in ("in_ying2025_table7", "verified_in_original", "in_png"):
        o[k] = r[k] == "True"
    o["year"] = int(r["year"]) if r["year"] else None
    return o
pngs = sorted(os.path.abspath(p) for p in glob.glob(os.path.join(LB, "lit_ages_table*.png")) + [os.path.join(LB, "lit_ages_refs.png")])
out = dict(rows=[conv(r) for r in rows], pngs=pngs, bibliography=lat.bibliography(rows))
json.dump(out, open(os.path.join(LB, "lit_ages.json"), "w"), indent=1, ensure_ascii=False)
json.load(open(os.path.join(LB, "lit_ages.json")))
print(len(out["rows"]), "rows;", len(out["bibliography"]), "refs;", pngs)
