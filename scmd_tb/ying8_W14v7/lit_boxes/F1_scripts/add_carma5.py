#!/usr/bin/env python3
"""F1_final (CRITIC fixes 1, 7): append the CARMA V ages (arXiv:2608.27611, Table tab:results, read in the original at
dl/critic/arx_2608.27611/x/aa61469-26.tex l.134/156/159/164) to L1/L5/L6/L7 'ages', and fix the Thompson+2020 distance
in L8 ages[6]. Pre-fix copies in F1_scripts/before/. Idempotent (skips if already present)."""
import json
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes"
SRC = "Aguado-Agelet et al. 2026 (CARMA V), arXiv:2608.27611 (accepted A&A per the arXiv comments)"
NOTE = ("BaSTI isochrone fit, Gaussian priors on [M/H] and E(B-V) centred on Harris 2010 and on DM centred on BV21 "
        "(typical sd 0.05 dex / 0.05 mag / 0.10 mag; tex l.196): its DM/E(B-V) are isochrone fits pulled toward BV21/Harris, "
        "cross-checks only. Progenitor {prog}. Added by F1_final (CRITIC W10).")
ROWS = {"L1_NGC4147": (13.06, "13.06 +0.13/-0.30", "DM 16.43 +- 0.01 (mu0)", "E(B-V) 0.00 +- 0.01", -1.52, "+0.05/-0.02", 134, "GSE"),
        "L5_NGC5053": (13.18, "13.18 +0.26/-0.28", "DM 16.15 +0.02/-0.01 (mu0)", "E(B-V) 0.01 +- 0.01", -1.84, "+0.14/-0.17", 156, "H99"),
        "L7_M15": (13.34, "13.34 +0.36/-0.27", "DM 15.08 +- 0.01 (mu0)", "E(B-V) 0.08 +- 0.00", -1.85, "+-0.02", 159, "H99-GSE"),
        "L6_NGC5466": (13.17, "13.17 +0.10/-0.28", "DM 16.00 +0.01/-0.02 (mu0)", "E(B-V) 0.00 +- 0.01", -1.69, "+0.06/-0.01", 164, "Seq-GSE")}
for f, (age, et, dist, red, mh, mhe, line, prog) in ROWS.items():
    d = json.load(open(f"{H}/{f}.json"))
    if any(a["short_ref"] == "CARMA V 2026" for a in d["ages"]):
        print(f, "already has CARMA V"); continue
    lo, hi = [float(x) for x in et.split(" ")[1].replace("+", "").split("/-")]
    d["ages"].append(dict(age=age, err_stat=round((lo + hi) / 2, 3), err_sys=None, err_text=et, feh=None, distance=dist,
                          reddening=red, method="Bayesian isochrone fit", models="BaSTI", data="HST ACS F606W/F814W (HUGS / ACS GCS)",
                          short_ref="CARMA V 2026", source=SRC, where=f"aa61469-26.tex Table tab:results l.{line}",
                          in_ying2025_table7=False, absolute_or_relative="absolute", verified_in_original=True,
                          notes=f"[M/H] {mh} {mhe}. " + NOTE.format(prog=prog)))
    print(f, "-> ages index", len(d["ages"]) - 1)
    json.dump(d, open(f"{H}/{f}.json", "w"), indent=1, ensure_ascii=False)
d = json.load(open(f"{H}/L8_47Tuc.json"))
a = d["ages"][6]
assert a["short_ref"] == "Thompson+2020"
if not a["distance"].startswith("mu0 13.29"):
    a["distance"] = "mu0 13.29 (EB; 4.55 +- 0.03 kpc); 13.224 used for the CMD comparison in a figure caption"
    a["notes"] += ("; F1_final (CRITIC fix 7): the paper's distance is 4.55 +- 0.03 kpc = mu0 13.29 (l.773-776; stars 13.283-13.306); "
                   "13.224 appears only in a figure caption (l.964), for the CMD comparison behind the 12.0 Gyr")
    json.dump(d, open(f"{H}/L8_47Tuc.json", "w"), indent=1, ensure_ascii=False)
    print("L8 Thompson distance fixed")
