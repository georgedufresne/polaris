"""Compare production_lit/<FIT>/summary.json (after STATFIX) with statfix/prod_before/<FIT>/summary.json (before)."""
import json, os, glob
L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
out = {}
for f in sorted(glob.glob(f"{L}/statfix/prod_before/*/summary.json")):
    fit = f.split("/")[-2]
    a, b = json.load(open(f)), json.load(open(f"{L}/production_lit/{fit}/summary.json"))
    r = dict(reproduces=b["reproduction"].get("reproduces"), max_abs_diff=b["reproduction"].get("max_abs_diff"))
    same, chg = [], {}
    for k, va in a["variants"].items():
        vb = b["variants"].get(k)
        if va is None or vb is None:
            if (va is None) != (vb is None): chg[k] = "None-ness changed"
            continue
        dm = abs(va["age_mean"] - vb["age_mean"]); ds = abs(va["age_sd"] - vb["age_sd"])
        dmc = vb["mc_sd_mean"] - va["mc_sd_mean"]; dc = vb["age_ceiling"] - va["age_ceiling"]
        if dm < 1e-12 and ds < 1e-12 and abs(dc) < 1e-12:
            same.append(k)
        else:
            chg[k] = f"mean {va['age_mean']:.3f}->{vb['age_mean']:.3f}, sd {va['age_sd']:.3f}->{vb['age_sd']:.3f}, ceil {va['age_ceiling']:.4f}->{vb['age_ceiling']:.4f}, flag '{va['flag']}'->'{vb['flag']}'"
        r.setdefault("mc_change_max", 0.0); r["mc_change_max"] = max(r["mc_change_max"], abs(dmc))
    r["unchanged_variants"] = same; r["changed"] = chg
    r["primary_before"] = a["primary"]["text"] if a.get("primary") else None
    r["primary_after"] = b["primary"]["text"] if b.get("primary") else None
    out[fit] = r
    print(f"== {fit}: reproduces {r['reproduces']} ({r['max_abs_diff']:.1e}); unchanged {len(same)} variants; max |MC change| {r.get('mc_change_max', 0):.4f}")
    for k, v in chg.items(): print(f"   changed {k}: {v}")
    print(f"   before: {r['primary_before']}\n   after:  {r['primary_after']}")
json.dump(out, open(f"{L}/statfix/compare_before_after.json", "w"), indent=1)
