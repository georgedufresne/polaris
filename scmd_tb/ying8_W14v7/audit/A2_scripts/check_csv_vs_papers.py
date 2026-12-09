#!/usr/bin/env python3
"""A2 audit: compare scmd_tb/literature/gc_mass_functions.csv with Ebrahimi+2020 Table 4 and SB17 Table 1 (LaTeX sources)."""
import re, sys
import pandas as pd
A = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_lit"
csv = pd.read_csv("/dartfs-hpc/scratch/f007058/scmd_tb/literature/gc_mass_functions.csv")

def rows(tex, first, last):
    out = {}
    lines = open(tex, encoding="latin-1").read().split("\n")[first - 1:last]
    txt = " ".join(lines).replace("\\\\", "\n")
    for ln in txt.split("\n"):
        m = re.match(r"\s*(?:\\hline)?\s*(\d{3,4})\s*&\s*([-+]?\s*\d+\.\d+)\s*\$\\pm\$\s*(\d+\.\d+)", ln)
        if m:
            out[int(m[1])] = (float(m[2].replace(" ", "")), float(m[3]))
    return out

eb = rows(f"{A}/ebrahimi2020/x/H_Ebrahimi.tex", 711, 750)
sb = rows(f"{A}/sb2017/x/SollimaR1_plain.tex", 214, 262)
print(f"Ebrahimi+2020 Table 4 rows parsed: {len(eb)}; SB17 Table 1 rows parsed: {len(sb)}; csv rows: {len(csv)}")
bad = 0
for _, r in csv.iterrows():
    e = eb.get(int(r.ngc))
    if e is None or abs(e[0] - r.alpha) > 1e-9 or abs(e[1] - r.alpha_err) > 1e-9:
        bad += 1
        print("MISMATCH vs Ebrahimi:", int(r.ngc), r.alpha, r.alpha_err, e)
print(f"csv alpha+-err vs Ebrahimi Table 4: {len(csv) - bad} of {len(csv)} identical")
print(f"clusters in csv missing from Ebrahimi: {sorted(set(csv.ngc) - set(eb))}; in Ebrahimi missing from csv: {sorted(set(eb) - set(csv.ngc))}")
same_sb = [n for n in csv.ngc if n in sb and abs(sb[n][0] - csv.set_index('ngc').alpha[n]) < 1e-9]
print(f"csv rows also in SB17: {sum(n in sb for n in csv.ngc)}; with identical alpha: {len(same_sb)} {same_sb}")
print(f"SB17 clusters not in csv: {sorted(set(sb) - set(csv.ngc))}")
print("\nTarget clusters (alpha +- err):")
paust = {104: (-0.84, 0.12), 5053: (-1.46, 0.22), 5466: (-1.15, 0.03), 6362: (-0.49, 0.04), 7099: (-0.92, 0.06), 6341: (-1.23, 0.08)}
for n in (104, 4147, 5053, 5466, 6362, 6809, 7078, 7099):
    print(f"NGC {n}: Ebrahimi20 {eb.get(n)}  SB17 {sb.get(n)}  Paust10 {paust.get(n)}")
