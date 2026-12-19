#!/usr/bin/env python3
"""Results table of the literature-box refits (lit_fits statistics; STATS.md sect. 2 defines the primary number).
    collect_results.py      (no arguments) -> lit_fits/results.csv, results.md, results_table.png
For every fit: production (old box) vs flat literature box vs literature prior (primary: mean +- sd +- MC +- rule), n_eff,
flags, the Lengen ladder range, and Ying et al. 2025 Table 7 (2D KS). Refits: lit_fits/fits/<FIT>_refined/posterior_lit/
summary.json (posterior_lit.py is run here only if that file is missing and the refit has finished). Non-refitted fits
(NGC 6362 W, 47 Tuc DSEP4/W, M15 DSEP4/W/Ying-iso) and the old-grid previews of pending refits: posterior_lit.py on the
production dir with --out lit_fits/production_lit/<FIT> (rerun when missing or older than posterior_lit.py). Never fails
because a refit is missing: such rows show the old-grid preview (marked) or "pending"."""
import json
import os
import subprocess
import sys

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

L = os.path.dirname(os.path.abspath(__file__))
PY = "/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python"
sys.path.insert(0, L)
from posterior_lit import SPEC  # noqa: E402

YING = {"M15": ("13.39 ± 0.39", "not reproducible from his files (F25)"),
        "M30": ("12.57 ± 0.54", ""),
        "M55": ("12.22 ± 0.56", "set by his E >= 0.08 floor; open box 14.12 ± 1.61 (F06)"),
        "NGC4147": ("12.48 ± 0.54", ""),
        "NGC5053": ("13.14 ± 0.54", "his 2D-KS file gives 11.93 ± 0.53 (F03)"),
        "NGC5466": ("11.82 ± 0.73", ""),
        "NGC6362": ("11.61 ± 0.98", "not reproducible (F30)"),
        "47Tuc": ("11.76 ± 0.76", "not reproducible (F24)")}
NAMES = {"M15": "M15 (NGC 7078)", "M30": "M30 (NGC 7099)", "M55": "M55 (NGC 6809)", "NGC4147": "NGC 4147",
         "NGC5053": "NGC 5053", "NGC5466": "NGC 5466", "NGC6362": "NGC 6362", "47Tuc": "47 Tuc (NGC 104)"}
# (FIT, refitted in lit_fits?)  in table order
ORDER = [('M15_DSEP4', False), ('M15_D4VC', True), ('M15_W', False), ('M15_WVC', True), ('M15_W8', True), ('M15_yingiso', False), ('M30_W', True), ('M30_WVC', True), ('M30_W8', True), ('M30_H8', True), ('M30_D4', True), ('M30_D4VC', True), ('M30_yingiso', True), ('M55_W', True), ('M55A_W', True), ('M55A_WVC', True), ('M55A_W8', True), ('M55A_D4', True), ('M55A_D4VC', True), ('M55_yingiso', True), ('NGC4147_W', True), ('NGC4147_WVC', True), ('NGC4147_W8', True), ('NGC4147_D4', True), ('NGC4147_D4VC', True), ('NGC4147_yingiso', True), ('NGC5053_W', True), ('NGC5053_WVC', True), ('NGC5053_W8', True), ('NGC5053_yingiso', True), ('NGC5466_W', True), ('NGC5466_WVC', True), ('NGC5466_W8', True), ('NGC5466_D4', True), ('NGC5466_D4VC', True), ('NGC5466_yingiso', True), ('NGC6362_W', False), ('NGC6362_WVC', True), ('NGC6362_W8', True), ('47Tuc_DSEP4', False), ('47Tuc_D4VC', True), ('47Tuc_W', False), ('47Tuc_WVC', True), ('47Tuc_W8', True)]


def run_post(d, fit, out=None, var=None):
    cmd = [PY, f"{L}/posterior_lit.py", d, fit] + (["--out", out] if out else []) + (["--var", var] if var else [])
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        print(f"posterior_lit FAILED for {fit} ({d}):\n{r.stderr[-2000:]}")
    return r.returncode == 0


def production_summary(fit):
    """posterior_lit on the production dir (old grid) -> production_lit/<FIT>/summary.json, rerun if stale."""
    sp = SPEC[fit]
    if not sp.get("prod_dir") or not os.path.exists(f"{sp['prod_dir']}/combined_2d_ks_results.csv"):
        return None
    out = f"{L}/production_lit/{fit}"
    f = f"{out}/summary.json"
    if not os.path.exists(f) or os.path.getmtime(f) < os.path.getmtime(f"{L}/posterior_lit.py"):
        run_post(sp["prod_dir"], fit, out)
    return json.load(open(f)) if os.path.exists(f) else None


def refit_summary(fit):
    d = f"{L}/fits/{fit}_refined"
    if not os.path.exists(f"{d}/posterior_strict/posterior_summary.csv"):
        return None, False
    f = f"{d}/posterior_lit/summary.json"
    if not os.path.exists(f):
        run_post(d, fit, var=SPEC[fit]["var"] if fit == "M55A_W" else None)
    stale = os.path.exists(f) and os.path.getmtime(f) < os.path.getmtime(f"{L}/posterior_lit.py")
    return (json.load(open(f)) if os.path.exists(f) else None), stale


def ms(v, key="age_mean", sd="age_sd"):
    return "—" if not v else f"{v[key]:.2f} ± {v[sd]:.2f}"


def main():
    recs = []
    for fit, refitted in ORDER:
        sp = SPEC[fit]
        # M55A_W's production comparator is the production M55 W fit (old [alpha/Fe] sets), not an M55A run
        prod = production_summary("M55_W" if fit == "M55A_W" else fit) if sp.get("prod_dir") else None
        ref, stale = refit_summary(fit) if refitted else (None, False)
        src = ref if ref else (prod if (prod and fit != "M55A_W") else None)
        status = ("refit" if ref else ("old-grid preview (refit pending)" if src else "pending")) if refitted \
            else ("production grid" if src else "missing")
        r = dict(fit=fit, cluster=sp["cluster"], model=sp["model"], status=status, stale=stale,
                 source=src["out_dir"] if src else "")
        pv = prod["variants"]["prod"] if prod else None
        r.update(prod_age=pv["age_mean"] if pv else None, prod_sd=pv["age_sd"] if pv else None,
                 prod_runs=pv["runs"] if pv else None, prod_flag=pv["flag"] if pv else "",
                 prod_reproduces=prod["reproduction"].get("reproduces") if prod else None,
                 prod_note=sp.get("prod_note", ""))
        if src:
            v = src["variants"]
            r["runs_used"] = src["runs_used"]
            r["best_z"] = src["best_z"]
            for k in ("prod", "oldbox", "box", "prior", "prior_noL", "prior_all", "prior_k2", "prior_k4", "prior_eq",
                      "prior_shift", "prior_prodcell", "prior_sum", "prior_sd08", "prior_dgauss"):
                x = v.get(k)
                key = "grid_strict" if k == "prod" else k
                r[f"{key}_age"] = x["age_mean"] if x else None
                r[f"{key}_sd"] = x["age_sd"] if x else None
                if k in ("box", "prior", "oldbox", "prod"):
                    r[f"{key}_flag"] = x["flag"] if x else ""
            p = v.get("prior")
            if p:
                r.update(prior_mc=p["mc_sd_mean"], prior_total=(p["age_sd"] ** 2 + p["mc_sd_mean"] ** 2) ** 0.5,
                         prior_median=p["age_median"], prior_p16=p["age_p16"], prior_p84=p["age_p84"],
                         prior_n_eff=p["n_eff"], prior_runs=p["runs"], prior_runs_total=p["runs_total"],
                         prior_top1gyr=p["top1gyr"], prior_ceiling=p["age_ceiling"], prior_truncating=p["truncating"],
                         **{f"prior_edge_{k}": e for k, e in p["edges"].items()},
                         prior_mu0=p["mu0_mean"], prior_z_mu0=p["z_mu0"], prior_E=p["E_mean"], prior_z_E=p["z_E"])
                pm = src.get("primary") or {}
                fr = (src.get("frontier") or {}).get("prior") or {}
                r.update(prior_rule_half=pm.get("rule_half_range"), prior_total_rule=pm.get("total_sd_with_rule"),
                         prior_frontier_weight=fr.get("frontier_weight"), prior_frontier_age=fr.get("age_frontier"),
                         prior_rest_age=fr.get("age_rest"), prior_one_step=fr.get("age_mean_one_step_bound"))
            lad = [v[k]["age_mean"] for k in ("prior_noL", "prior_all") if v.get(k)]
            r["ladder"] = f"{min(lad):.2f}–{max(lad):.2f}" if len(lad) == 2 else ""
            RULE = ("prior", "prior_k2", "prior_k4", "prior_eq", "prior_shift")
            rule = [v[k]["age_mean"] for k in RULE if v.get(k)]
            none = [k.replace("prior_", "") for k in RULE if k in v and not v.get(k)]
            r["rule_min"], r["rule_max"] = (min(rule), max(rule)) if rule else (None, None)
            r["rule_none"] = ",".join(none)
            r["rule"] = (f"{min(rule):.2f}–{max(rule):.2f}" if rule else "") + (f" ({'/'.join(none)}: none)" if none else "")
        y = YING[sp["cluster"]]
        r.update(ying=y[0], ying_note=y[1])
        recs.append(r)
    df = pd.DataFrame(recs)
    df.to_csv(f"{L}/results.csv", index=False)

    # ---- markdown
    lines = ["# lit_fits results: literature-prior ages (Gyr)", "",
             "Generated by `collect_results.py` from `fits/<FIT>_refined/posterior_lit/summary.json` (refits) and "
             "`production_lit/<FIT>/summary.json` (production grids). Primary = literature prior (STATS.md sect. 2): "
             "**mean ± sd (posterior) ± MC (bootstrap over runs, physics-sample noise at a fixed CRN seed, null and data) "
             "± rule (half-range of the primary under cut k = 2 / 3 / 4, equal weights, shifted null: an estimator "
             "systematic of the ABC tolerance, up to ~1 sd)**. total = sd ⊕ MC ⊕ rule. The sd is the spread of acceptable "
             "(physics, age) cells, not a calibrated credible interval for the real fits (STATS.md 1.5, 2). Not in the "
             "total: the CRN-seed term (audit F07: 0..+0.9 Gyr older without it) and the minimiser's truncation of the "
             "prior (frontier: share of the weight whose chosen cell has an unscored neighbour of higher prior). "
             "Ladder = prior centred on m_noL .. m_all with the conditional sd (one common systematic for all clusters; "
             "the adopted prior already marginalises it: never add it to a cluster's sd). * = >= 2 % weight on a grid edge "
             "that truncates the prior; ‡ = >= 5 % at the runs' age ceiling. Production = the reported strict posterior "
             "(old box, old grid; reproduced exactly).", "",
             "| cluster | isochrones | status | production (old box) | flat literature box | **literature prior ± sd ± MC ± rule** | total | n_eff | runs | ladder m_noL–m_all | rule range (k 2–4, eq., shift) | median [16–84] | Ying 2025 T7 (2D KS) | notes |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in recs:
        ok = r.get("prior_age") is not None
        note = "; ".join(x for x in (r.get("prod_note", ""), r.get("ying_note", ""),
                                     "summary older than posterior_lit.py" if r["stale"] else "") if x)
        lines.append("| " + " | ".join([
            NAMES[r["cluster"]], r["model"], r["status"],
            (f"{r['prod_age']:.2f} ± {r['prod_sd']:.2f}{r['prod_flag']}" if r.get("prod_age") is not None else "—"),
            (f"{r['box_age']:.2f} ± {r['box_sd']:.2f}{r.get('box_flag', '')}" if r.get("box_age") is not None else "—"),
            (f"**{r['prior_age']:.2f} ± {r['prior_sd']:.2f} ± {r['prior_mc']:.2f} ± {r['prior_rule_half']:.2f}"
             f"{r.get('prior_flag', '')}**" if ok else "pending"),
            (f"{r['prior_total_rule']:.2f}" if ok else ""), (f"{r['prior_n_eff']:.0f}" if ok else ""),
            (f"{r['prior_runs']}/{r['prior_runs_total']}" if ok else ""), r.get("ladder", ""), r.get("rule", ""),
            (f"{r['prior_median']:.2f} [{r['prior_p16']:.2f}–{r['prior_p84']:.2f}]" if ok else ""),
            r["ying"], note]) + " |")
    lines += ["", "Robustness of the primary (same rows): cut k = 2 / 4, equal weights, shifted null, production cell x prior, "
              "(mu, E) summed over the scored cells instead of maximised, sd(mu0) x 0.8, likelihood-like kernel (dgauss); "
              "refits also: strict rule in the old box on the new grid (oldbox) and on the whole new grid. Frontier: weight "
              "share whose product-max cell has an unscored neighbour of higher prior, their mean age vs the rest, and the "
              "primary if each such pair gained its neighbour's prior at unchanged KS (an INFERRED one-step bound).", "",
              "| fit | k = 2 | k = 4 | equal weights | shifted null | prod. cell x prior | sum over cells | sd(mu0) x 0.8 | dgauss | oldbox (new grid) | strict, whole grid | weight top 1 Gyr | at ceiling | frontier weight (age vs rest; one-step) | implied mu0 (z) | E68 (z) | best z |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in recs:
        if r.get("prior_age") is None:
            continue

        def g(k):
            if r.get(k + "_age") is not None and r[k + "_age"] == r[k + "_age"]:
                return f"{r[k + '_age']:.2f}"
            return "none" if k in ("prior_k2", "prior_k4", "prior_eq", "prior_shift") else "—"

        fw = r.get("prior_frontier_weight")
        frs = (f"{fw:.2f} ({r['prior_frontier_age']:.2f} vs {r['prior_rest_age']:.2f}; {r['prior_one_step']:.2f})"
               if fw and r.get("prior_frontier_age") is not None and r.get("prior_rest_age") is not None
               else (f"{fw:.2f}" if fw is not None else "—"))
        lines.append(f"| {r['fit']} | {g('prior_k2')} | {g('prior_k4')} | {g('prior_eq')} | {g('prior_shift')} | "
                     f"{g('prior_prodcell')} | {g('prior_sum')} | {g('prior_sd08')} | {g('prior_dgauss')} | {g('oldbox')} | "
                     f"{g('grid_strict')} | {r['prior_top1gyr']:.2f} | {r['prior_ceiling']:.2f} | {frs} | "
                     f"{r['prior_mu0']:.3f} ({r['prior_z_mu0']:+.1f}) | {r['prior_E']:.4f} ({r['prior_z_E']:+.1f}) | "
                     f"{r['best_z']:+.2f} |")
    open(f"{L}/results.md", "w").write("\n".join(lines) + "\n")

    # ---- PNG (style of ../age_table.py)
    INK, MUTED, RULE, BAND = "#1a1a1a", "#5f5e5a", "#d9d8d4", "#f4f3f0"
    cols = ["Cluster", "Isochrones (runs)", "Production\n(old box)", "Flat literature\nbox",
            "Literature prior (primary)\n± sd ± MC ± rule", "total / n_eff", "Ladder\nm_noL–m_all",
            "Rule range\nk 2–4, eq., shift", "Ying 2025\n2D KS"]
    xs = [0.006, 0.112, 0.276, 0.366, 0.456, 0.618, 0.700, 0.782, 0.893]
    table, groups, prev = [], [], None
    for r in recs:
        ok = r.get("prior_age") is not None
        first = r["cluster"] != prev
        prev = r["cluster"]
        st = "" if r["status"] in ("refit", "production grid") else (" †" if "preview" in r["status"] else "")
        table.append([NAMES[r["cluster"]] if first else "",
                      r["model"].replace("DSEP4, Monte Carlo on", "DSEP4 (MC on)") + (f"  ({r['prior_runs_total']})" if ok else ""),
                      f"{r['prod_age']:.2f} ± {r['prod_sd']:.2f}{r['prod_flag']}" if r.get("prod_age") is not None else "—",
                      f"{r['box_age']:.2f} ± {r['box_sd']:.2f}{r.get('box_flag', '')}" if r.get("box_age") is not None else "—",
                      (f"{r['prior_age']:.2f} ± {r['prior_sd']:.2f} ± {r['prior_mc']:.2f} ± {r['prior_rule_half']:.2f}"
                       f"{r.get('prior_flag', '')}{st}" if ok else "pending"),
                      f"{r['prior_total_rule']:.2f} / {r['prior_n_eff']:.0f}" if ok else "",
                      r.get("ladder", ""), r.get("rule", ""),
                      (r["ying"] + (" (11.93)" if r["cluster"] == "NGC5053" else "")) if first else ""])
        groups.append(first)
    nrow = len(table)
    fig_h = 0.42 * (nrow + 2) + 1.6
    fig, ax = plt.subplots(figsize=(16.5, fig_h))
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    y0 = nrow + 1.2
    ax.text(0.008, nrow + 2.05, "Absolute ages (Gyr) with literature distance/reddening priors vs Ying et al. 2025",
            fontsize=14, weight="bold", color=INK, va="center")
    for x, c in zip(xs, cols):
        ax.text(x, y0, c, fontsize=10, weight="bold", color=INK, va="center")
    ax.plot([0.003, 0.997], [y0 - 0.55] * 2, color=INK, lw=1)
    group = -1
    for i, (r, first) in enumerate(zip(table, groups)):
        y = y0 - 1.1 - i
        if first:
            group += 1
            if i:
                ax.plot([0.003, 0.997], [y + 0.5] * 2, color=RULE, lw=0.8)
        if group % 2 == 1:
            ax.add_patch(plt.Rectangle((0.003, y - 0.5), 0.994, 1.0, color=BAND, zorder=0, lw=0))
        for j, (x, v) in enumerate(zip(xs, r)):
            muted = j in (1, 5, 6, 7) or v in ("pending", "—")
            ax.text(x, y, v, fontsize=10, color=MUTED if muted else INK, va="center",
                    weight="bold" if j in (0, 4) and v not in ("pending",) else "normal")
    yb = y0 - 0.6 - nrow
    ax.plot([0.003, 0.997], [yb] * 2, color=INK, lw=1)
    notes = ["Primary: Gaussian prior on implied mu0 = mu606 - 2.68 E68 and on E68 (lit_boxes/BOXES.json) x null-KDE weight, KS <= null mean + 3 sd; "
             "mean ± sd (spread of acceptable cells, not a calibrated interval) ± MC (bootstrap over runs) ± rule (half of the rule range).",
             "total = sd ⊕ MC ⊕ rule. Not included: the CRN-seed term (audit F07: 0 to +0.9 Gyr older without it) and the minimiser's truncation of the prior (results.md frontier column).",
             "* >= 2 % of the weight on a grid edge that truncates the prior;  ‡ >= 5 % at the runs' age ceiling;  † old-grid preview, refit pending.",
             "Rule range: the primary with the cut at 2 / 4 null sd, equal weights, the shifted null ('none': no cell passes). An estimator systematic up to ~1 sd (STATS.md 3.5).",
             "Ladder: prior centred on m_noL / m_all (Lengen+2026 left out / in) with the conditional sd: one systematic common to all clusters, already inside each sd. "
             "NGC 5053: (11.93) = Ying's own 2D-KS result file (audit F03).",
             "Ying's M15, 47 Tuc and NGC 6362 rows cannot be reproduced from his files (F24, F25, F30); his M55 age is set by an E >= 0.08 floor (F06). "
             "M55A: W with [alpha/Fe] N(0.4, 0.1)."]
    for k, t in enumerate(notes):
        ax.text(0.008, yb - 0.45 - 0.42 * k, t, fontsize=8.3, color=MUTED, va="center")
    ax.set_ylim(yb - 0.45 - 0.42 * len(notes), nrow + 2.4)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
    fig.savefig(f"{L}/results_table.png", dpi=160, facecolor="white")
    plt.close(fig)
    print(f"{L}/results.csv, results.md, results_table.png ({sum(r.get('prior_age') is not None for r in recs)} of "
          f"{len(recs)} fits with a primary number)")


if __name__ == "__main__":
    main()
