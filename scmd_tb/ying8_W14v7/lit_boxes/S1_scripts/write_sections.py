#!/usr/bin/env python3
"""S1: per-cluster sections of BOXES.md (stdout) from boxes_core.json, preview_*.json, ngc6791_box.json, boxes.csv."""
import csv, json
S1 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/S1_scripts"
core = json.load(open(f"{S1}/boxes_core.json"))
rows = {r["fit"]: r for r in csv.DictReader(open(f"{S1}/../boxes.csv"))}
ORDER = [("M15", ["M15_DSEP4", "M15_W", "M15_yingiso"]), ("47Tuc", ["47Tuc_DSEP4", "47Tuc_W"]), ("M30", ["M30_W"]),
         ("M55", ["M55_W"]), ("NGC4147", ["NGC4147_W", "NGC4147_yingiso"]), ("NGC5053", ["NGC5053_W"]),
         ("NGC5466", ["NGC5466_W"]), ("NGC6362", ["NGC6362_W"])]
def st(p):
    if p is None: return "no cell passes", "", "", "", ""
    te = {k: round(v, 3) for k, v in p["truncating_edge"].items() if v > 0.0005}
    be = {k: round(v, 3) for k, v in p["box_edge"].items() if v > 0.0005}
    return (f"{p['age']:.2f} +- {p['sd']:.2f}", f"{p['runs']}", f"{p['mu']:.3f} / {p['E']:.4f} / {p['mu0']:.3f}",
            f"{p['truncating_any']:.3f} {te if te else ''}", f"{be if be else '-'}; ceiling {p['age_ceiling']:.3f}")
print("\n## 3. Coverage of the new boxes by the existing grids, and the grid additions (Slurm runs: the user's decision; nothing submitted)\n")
print("Coverage = area fraction of the +-3 sigma parallelogram (and of its +-2 sigma core) inside the existing refined grid, and the Gaussian prior's mass inside it (Monte Carlo, `make_boxes.py`). Additions are given as `setup.json` entries (`[start, stop, step]`, np.arange semantics as in the existing files; dm step 0.01; E at the fit's stage-1 step, refined later in 0.001 steps), for the 3-sigma flat box and for a +-4 sigma grid (needed for the prior). The grids stay rectangles (the pipeline has no sheared grid), so part of each new rectangle lies outside the parallelogram.\n")
print("| fit | existing grid mu606 / E68 | cover box 3s | cover core 2s | prior mass in grid | 3-sigma: dm_grid / ebv_grid | new cells (3 sigma) | +-4 sigma: dm_grid / ebv_grid | cells per age old -> 3s / 4s |")
print("|---|---|---|---|---|---|---|---|---|")
for cl, fits in ORDER:
    for f in fits:
        fc = core["fits"][f]; a3, a4 = fc["additions"]["box3s"], fc["additions"]["prior4s"]; c = fc["coverage"]
        print(f"| {f} | {fc['grid_mu606'][0]:.2f}-{fc['grid_mu606'][1]:.2f} / {fc['grid_E68'][0]:.3f}-{fc['grid_E68'][1]:.3f} | {c['box3s']:.2f} | {c['box2s']:.2f} | {c['prior_mass']:.2f} | `{a3['dm_grid']}` / `{a3['ebv_grid']}` | {'; '.join(a3['slabs'])} | `{a4['dm_grid']}` / `{a4['ebv_grid']}` | {a3['cells_per_age_old']} -> {a3['cells_per_age_new']} / {a4['cells_per_age_new']} |")
print("\n## 4. Per cluster: centre, sigma, box, prior, preview\n")
print("Preview columns: age mean +- sd (weighted (run, age) rows), runs with weight, weighted mean mu606 / E68 / implied mu0, weight on existing-grid edges that cut into the new box (truncation), weight on the new box's own edges and at the age ceiling. Flags (same rule for every row, production included): TRUNCATED = >= 2 % weight on a truncating grid edge (not a final number); age-ceiling = >= 5 % at the run's age ceiling; box-edge = >= 5 % on the new box's own edges (box rows). Rows (ii-a)/(ii-b) bracket the prior with the two distance ladders (one common systematic for all clusters).\n")
for cl, fits in ORDER:
    b = core[cl]
    print(f"### {cl}\n")
    print(f"- mu0 = **{b['mu0']:.3f} +- {b['mu0_sd']:.3f}** (m_all {b['m_all']:.3f}, m_noL {b['m_noL']:.3f}; sf {b['sf']:.3f}, sys {b['sys']:.2f}, half-split {b['half']:.3f}, R term {0.1*b['E68']:.4f}, zp 0.02; literature-only sd {b['mu0_sd_lit']:.3f}). "
          f"E(B-V) = **{b['ebv']:.3f} +- {b['ebv_sd']:.3f}** (L report sd {b['ebv_sd_lit']:.3f}; {b['ebv_src']}) -> E68 = **{b['E68']:.4f} +- {b['E68_sd']:.4f}** (DR term {b['dr68']}); mu606 centre {b['mu606']:.3f} +- {b['mu606_sd']:.3f}.")
    print(f"- Box: implied mu0 {b['box_mu0'][0]:.3f}-{b['box_mu0'][1]:.3f}, E68 {b['box_E68'][0]:.4f}-{b['box_E68'][1]:.4f}; grid rectangle mu606 {b['grid3'][0][0]:.2f}-{b['grid3'][0][1]:.2f}, E68 {b['grid3'][1][0]:.3f}-{b['grid3'][1][1]:.3f}; +-4 sigma {b['grid4'][0][0]:.2f}-{b['grid4'][0][1]:.2f} / {b['grid4'][1][0]:.3f}-{b['grid4'][1][1]:.3f}. Old box (Ying 2025 Table 4, main.tex l.155-200 via audit F06): mu {b['ying_t4'][0][0]}-{b['ying_t4'][0][1]}, E {b['ying_t4'][1][0]}-{b['ying_t4'][1][1]}.")
    print(f"- Prior: N(mu606 - 2.68 E68; {b['mu0']:.3f}, {b['mu0_sd']:.3f}) x N(E68; {b['E68']:.4f}, {b['E68_sd']:.4f}), E68 >= 0.\n")
    print("| fit | variant | age (Gyr) | runs | mu606 / E68 / mu0 | trunc. grid-edge weight | box-edge weight; age ceiling | flag |")
    print("|---|---|---|---|---|---|---|---|")
    for f in fits:
        pv = json.load(open(f"{S1}/preview_{f}.json")); r = rows[f]
        for v, lab in (("prod", f"(iii) production ({core['fits'][f]['production']}) {'REPRODUCES file' if pv['reproduces_production'] else 'MISMATCH'}"), ("box", "(i) new box x grid"), ("prior", "(ii) Gaussian prior"),
                       ("prior_noL", f"(ii-a) prior centred on m_noL {b['m_noL']:.3f}"), ("prior_all", f"(ii-b) prior centred on m_all {b['m_all']:.3f}"),
                       ("prior_Ecol", "(ii-c) prior, sd(E68) (+) 0.02 colour term"), ("prior_prodcell", "(ii-d) production cell x prior")):
            s = st(pv[v]); fl = ""
            if v == "prod": fl = r["flags_prod"]
            if v == "box": fl = r["flags_box"]
            if v == "prior": fl = r["flags_prior"]
            if v == "prior_noL": fl = r["flags_prior_noL"]
            if v == "prior_all": fl = r["flags_prior_all"]
            if v in ("prior_Ecol", "prior_prodcell") and pv[v] is not None:
                fl = ("*" if pv[v]["truncating_any"] >= 0.02 else "") + ("‡" if pv[v]["age_ceiling"] >= 0.05 else "")
            fl = fl.replace("*", "TRUNCATED ").replace("‡", "age-ceiling ").replace("§", "box-edge ").strip()
            print(f"| {f} | {lab} | {s[0]} | {s[1]} | {s[2]} | {s[3]} | {s[4]} | {fl} |")
    print()
