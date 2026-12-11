"""Markdown version of the drawn table (rows with in_png True) from ../lit_ages.csv -> stdout."""
import csv, os
L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lit_ages.csv")
rows = [r for r in csv.DictReader(open(L)) if r["in_png"] == "True"]
print("| cluster | age (Gyr) | mark | [Fe/H] | distance modulus | reddening | method (source) | verified in original |")
print("|---|---|---|---|---|---|---|---|")
prev = None
for r in rows:
    c = r["cluster"] if r["cluster"] != prev else ""
    prev = r["cluster"]
    print(f"| {c} | {r['disp_age']} | {r['mark']} | {r['disp_feh']} | {r['disp_dist']} | {r['disp_red']} | {r['disp_meth']} | "
          f"{'yes' if r['verified_in_original'] == 'True' else 'no'} |")
