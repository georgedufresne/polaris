#!/usr/bin/env python3
"""F1_final: regenerate BOXES.json (same structure as the S1 version, kept in F1_scripts/before/) from
S1_scripts/boxes_core.json, preview_<fit>.json and boxes.csv; adds the ladder bracket and the F1 sensitivity variants.
    make_boxes_json.py -> BOXES.json"""
import csv, json
H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes"
old = json.load(open(f"{H}/F1_scripts/before/BOXES.json"))
core = json.load(open(f"{H}/S1_scripts/boxes_core.json"))
csvr = {r["fit"]: r for r in csv.DictReader(open(f"{H}/boxes.csv"))}
FITS = {"M15": ["M15_DSEP4", "M15_W", "M15_yingiso"], "47Tuc": ["47Tuc_DSEP4", "47Tuc_W"], "M30": ["M30_W"], "M55": ["M55_W"],
        "NGC4147": ["NGC4147_W", "NGC4147_yingiso"], "NGC5053": ["NGC5053_W"], "NGC5466": ["NGC5466_W"], "NGC6362": ["NGC6362_W"]}


def r(d, n=4):
    if d is None:
        return None
    o = {}
    for k, v in d.items():
        o[k] = r(v, n) if isinstance(v, dict) else (round(v, n) if isinstance(v, float) else v)
    return o


boxes = []
for ob in old["boxes"]:
    cl = ob["cluster"]
    if cl == "NGC6791":
        boxes.append(ob)
        continue
    b = core[cl]
    nb = dict(cluster=cl, mu0=round(b["mu0"], 3), mu0_sd=round(b["mu0_sd"], 3), mu0_sd_literature_only=round(b["mu0_sd_lit"], 3),
              m_all=round(b["m_all"], 3), m_noLengen=round(b["m_noL"], 3),
              lengen_input=dict(mu_fit=b["lengen_input"][0], e_mufit=b["lengen_input"][1], sigma_used=round(b["lengen"][1], 4),
                                kind=b["lengen_kind"], source="VizieR J/A+A/706/A87"),
              ebv=b["ebv"], ebv_sd=round(b["ebv_sd"], 3), E68_center=round(b["E68"], 4), E68_sd=round(b["E68_sd"], 4),
              mu606_center=round(b["mu606"], 3), mu606_sd=round(b["mu606_sd"], 3), R=2.68,
              box_mu0=[round(x, 3) for x in b["box_mu0"]], box_E68=[round(x, 4) for x in b["box_E68"]],
              grid_mu606=list(b["grid3"][0]), grid_E68=list(b["grid3"][1]), grid4sigma_mu606=list(b["grid4"][0]),
              grid4sigma_E68=list(b["grid4"][1]), old_box_ying_T4=ob["old_box_ying_T4"],
              prior=dict(implied_mu0=dict(mean=round(b["mu0"], 3), sd=round(b["mu0_sd"], 3)),
                         E68=dict(mean=round(b["E68"], 4), sd=round(b["E68_sd"], 4), truncate_at=0.0),
                         definition="implied mu0 = mu606 - 2.68 E68; independent Gaussians",
                         ladder_bracket_centres=dict(m_noL=round(b["m_noL"], 3), m_all=round(b["m_all"], 3),
                                                     note="common systematic for all clusters (Lengen+2026 vs BV21 scale)")),
              families_used=[dict(family=n, mu0=v, sigma=s) for n, v, s in b["families"]])
    nb["existing_grid_coverage"] = {f: dict(existing_grid_mu606=core["fits"][f]["grid_mu606"], existing_grid_E68=core["fits"][f]["grid_E68"],
                                            **{k: round(v, 3) for k, v in core["fits"][f]["coverage"].items()}) for f in FITS[cl]}
    nb["grid_additions"] = {f: dict(needs_new_runs=core["fits"][f]["additions"]["prior4s"]["needs_new_runs"] or core["fits"][f]["additions"]["box3s"]["needs_new_runs"],
                                    box3s=core["fits"][f]["additions"]["box3s"], prior4s=core["fits"][f]["additions"]["prior4s"],
                                    stage1_E_step=core["fits"][f]["stage1_E_step"]) for f in FITS[cl]}
    pv = {}
    for f in FITS[cl]:
        p = json.load(open(f"{H}/S1_scripts/preview_{f}.json"))
        c = csvr[f]
        pv[f] = dict(production_variant=core["fits"][f]["production"], reproduces_production=p["reproduces_production"],
                     production=r(p["prod"]), new_box=r(p["box"]), prior=r(p["prior"]), prior_m_noL=r(p["prior_noL"]),
                     prior_m_all=r(p["prior_all"]), prior_Ecol_0p02=r(p["prior_Ecol"]), prior_production_cell=r(p["prior_prodcell"]),
                     flags_production=c["flags_prod"], flags_box=c["flags_box"], flags_prior=c["flags_prior"],
                     truncated_production="*" in c["flags_prod"], truncated_box="*" in c["flags_box"], truncated_prior="*" in c["flags_prior"])
    nb["preview"] = pv
    nb["sources"] = ob["sources"] + ["F1_final fixes (FIXES.md): exact Lengen inputs, Cerny/Kaluzny moved to adopted E(B-V), BV21 subdwarf sigma (+) 5|dE68| vs Dotter+2010 E(6-8)"]
    boxes.append(nb)
rule = old["rule"] + (" F1 (2026-12-11): exact Lengen VizieR inputs; reddening-dependent family distances with a documented dependence moved to the adopted"
                      " E(B-V) (Cerny+2020 dmu0/dE = -1.8 for all clusters; Kaluzny EBs mu0 = (m-M)_V - 3.1 E); BV21 subdwarf distances (dereddened"
                      " with Dotter+2010 DSEP-fit E(6-8)) kept but their family sigma inflated by 5|E68_adopted - E68_Dotter|. The mu0 centre choice"
                      " (m_noL vs m_all) is a common systematic: every prior age is bracketed by priors centred on m_noL and m_all.")
rec = ("Production: use the Gaussian prior on implied mu0 = mu606 - 2.68 E68 and on E68, multiplied into the null-KDE weights (best (run, age)"
       " cell by the product; the production cell then x prior gives the same ages within 0.03 Gyr), inside a grid covering at least +-4 sigma"
       " (prior4s dm_grid/ebv_grid per fit, 2.3-5.7x the current cells per age; new Slurm runs are the user's decision). Report every age with"
       " the m_noL..m_all ladder bracket as one common systematic (up to 1.26 Gyr for NGC 5053, 0.74 NGC 4147, 0.60 NGC 5466, 0.41 NGC 6362;"
       " <= 0.17 for M15, 47 Tuc, M30, M55). Keep the flat +-3 sigma box only as a sensitivity check: it is 0.48-0.75 mag wide in mu606, wider"
       " than the old 0.30-0.40 mag boxes, and barely constrains the age. M15 W, M30 W (E68 below the literature) and M15 DSEP4 (mu0 +2.4"
       " sigma) remain isochrone failures under any literature box. NGC 6791: fix the BC table (F34) first, then a +-4 sigma grid; no prior on the mock.")
json.dump(dict(rule=rule, boxes=boxes, recommendation=rec, files=dict(old["files"], fixes="FIXES.md", critic="CRITIC.md", report="REPORT.md")),
          open(f"{H}/BOXES.json", "w"), indent=1, ensure_ascii=False)
print("ok", len(boxes))
