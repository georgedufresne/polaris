#!/usr/bin/env python3
"""F1_final: summary table of the previews after the CRITIC fixes (S1_scripts/preview_<fit>.json), compared with the
pre-fix previews (F1_scripts/before/preview_<fit>.json). Truncation flag '*' = >= 2 % weight on an existing-grid edge
that cuts into the new box (same rule as boxes_table.py); '‡' = >= 5 % at the age ceiling.
    summarize_previews.py   -> stdout (markdown)"""
import json
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes"
FITS = ["M15_DSEP4", "M15_W", "M15_yingiso", "47Tuc_DSEP4", "47Tuc_W", "M30_W", "M55_W", "NGC4147_W", "NGC4147_yingiso",
        "NGC5053_W", "NGC5466_W", "NGC6362_W"]


def fl(p):
    if p is None:
        return ""
    return ("*" if p["truncating_any"] >= 0.02 else "") + ("‡" if p["age_ceiling"] >= 0.05 else "")


def a(p):
    return "no pass" if p is None else f"{p['age']:.2f} ± {p['sd']:.2f}{fl(p)}"


print("| fit | production | new box | prior (adopted centre) | prior before fixes | prior, m_noL centre | prior, m_all centre | "
      "range m_noL..m_all | prior + 0.02 colour term on E68 | production cell x prior |")
print("|---|---|---|---|---|---|---|---|---|---|")
for f in FITS:
    p = json.load(open(f"{H}/S1_scripts/preview_{f}.json"))
    q = json.load(open(f"{H}/F1_scripts/before/preview_{f}.json"))
    c = p["prior_centres"]
    rng = p["prior_all"]["age"] - p["prior_noL"]["age"]
    print(f"| {f} | {a(p['prod'])} | {a(p['box'])} | **{a(p['prior'])}** | {a(q['prior'])} | {a(p['prior_noL'])} ({c['m_noL']:.3f}) | "
          f"{a(p['prior_all'])} ({c['m_all']:.3f}) | {rng:+.2f} | {a(p['prior_Ecol'])} | {a(p['prior_prodcell'])} |")
