#!/usr/bin/env python3
"""Summary of one rescoring test against production on the same runs and ages (HYPO.md sect. 0).

    hypo_summary.py TEST      -> runs/<TEST>/SUMMARY.md, runs/<TEST>/summary.csv

Per fit: the production strict rule (posterior_lit variant "prod": KS <= null mean + 3 sd, null-KDE weights, best cell
per (run, age)) and the literature-prior primary ("prior"), for the test (runs/<TEST>/<FIT>), PROD (all production rows of
the same runs and ages, production null) and PRODLOCAL (production rows in the 3x3 neighbourhood of each start cell, the
cell footprint of the descent); best KS and z (each with its own null); the per-age best z profile.
Fits whose test posterior is missing are listed as pending."""
import json
import os
import sys

import numpy as np
import pandas as pd

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
sys.path.insert(0, f"{H}/code")
from hypo_rescore import RUNS, TESTS                                                    # noqa: E402

AGES = (10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0)


def one(D):
    p = f"{D}/posterior_lit/summary.json"
    if not os.path.exists(p):
        return None
    s = json.load(open(p))
    v = s["variants"]
    prof = pd.read_csv(f"{D}/posterior_lit/ks_profile.csv")
    prof["age_gyr"] = prof.age_gyr.round(1)
    out = dict(null_mean=s["null"]["mean"], null_sd=s["null"]["sd"], best_ks=s["best_ks"], best_z=s["best_z"],
               best_cell=s.get("best_cell"))
    for k in ("prod", "prior"):
        x = v.get(k) or {}
        out[f"{k}_mean"] = x.get("age_mean", np.nan)
        out[f"{k}_sd"] = x.get("age_sd", np.nan)
        out[f"{k}_mc"] = x.get("mc_sd_mean", np.nan)
        out[f"{k}_runs"] = x.get("runs", 0)
        out[f"{k}_neff"] = x.get("n_eff", np.nan)
        out[f"{k}_flag"] = x.get("flag", "")
    out["primary_text"] = s["primary"]["text"] if s.get("primary") else ""
    for a in AGES:
        r = prof[(prof.age_gyr - a).abs() < 1e-6]
        out[f"z{a:.0f}"] = float(r.best_z.iloc[0]) if len(r) else np.nan
    return out


def fmt(x, nd=2):
    return "—" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{nd}f}"


def main(test):
    rec, lines = [], [f"# {test}: rescored fits vs production on the same runs and ages", "",
                      "Strict = production rule (variant prod); prior = literature-prior primary; z = (KS - null mean) / "
                      "null sd with each table's own null; zA = best z at age A. PROD = all production rows of the same "
                      "300 runs and 0.2-Gyr ages; PRODLOCAL = production rows in the 3x3 neighbourhood of each start cell.",
                      "", "| fit | table | null mean ± sd | best KS (z) | strict age ± sd (runs) | prior age ± sd ± MC (runs, n_eff) "
                      "| " + " | ".join(f"z{a:.0f}" for a in AGES) + " |",
                      "|---|---|---|---|---|---|" + "---|" * len(AGES)]
    for fit in TESTS[test]:
        for kind, D in (("test", f"{RUNS}/{test}/{fit}"), ("PROD", f"{RUNS}/PROD/{fit}"),
                        ("PRODLOCAL", f"{RUNS}/PRODLOCAL/{fit}")):
            o = one(D)
            if o is None:
                lines.append(f"| {fit} | {kind} | pending | | | | " + " | " * len(AGES))
                continue
            rec.append(dict(test=test, fit=fit, table=kind, **{k: v for k, v in o.items() if k != "best_cell"}))
            lines.append(f"| {fit} | {kind} | {o['null_mean']:.5f} ± {o['null_sd']:.5f} | {o['best_ks']:.5f} ({o['best_z']:+.2f}) | "
                         f"{fmt(o['prod_mean'])} ± {fmt(o['prod_sd'])} ({o['prod_runs']}){o['prod_flag']} | "
                         f"{fmt(o['prior_mean'])} ± {fmt(o['prior_sd'])} ± {fmt(o['prior_mc'])} ({o['prior_runs']}, "
                         f"{fmt(o['prior_neff'], 0)}){o['prior_flag']} | " + " | ".join(fmt(o[f'z{a:.0f}'], 1) for a in AGES) + " |")
    df = pd.DataFrame(rec)
    if len(df):
        lines += ["", "Test minus PROD (same runs and ages):", ""]
        for fit in TESTS[test]:
            t, p = df[(df.fit == fit) & (df.table == "test")], df[(df.fit == fit) & (df.table == "PROD")]
            pl = df[(df.fit == fit) & (df.table == "PRODLOCAL")]
            if len(t) and len(p):
                t, p = t.iloc[0], p.iloc[0]
                d_l = (t.prior_mean - pl.iloc[0].prior_mean) if len(pl) else np.nan
                lines.append(f"- {fit}: strict {t.prod_mean - p.prod_mean:+.2f} Gyr, prior {t.prior_mean - p.prior_mean:+.2f} Gyr "
                             f"(vs PRODLOCAL {d_l:+.2f}); best z {t.best_z:+.2f} vs {p.best_z:+.2f}; z12 {t.z12:+.1f} vs "
                             f"{p.z12:+.1f}; z16 {t.z16:+.1f} vs {p.z16:+.1f}")
        df.to_csv(f"{RUNS}/{test}/summary.csv", index=False)
    os.makedirs(f"{RUNS}/{test}", exist_ok=True)
    open(f"{RUNS}/{test}/SUMMARY.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1])
