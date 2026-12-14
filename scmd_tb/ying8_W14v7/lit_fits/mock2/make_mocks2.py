#!/usr/bin/env python3
"""Second injection-recovery mock set (lit_fits/mock2; user request 2026-12-14 after mocks A/B came back BIASED).

Generalises ../mock/make_mocks.py (read its docstring for how a mock enters like-for-like; the code is the same frozen
copy ../mock/code_mock with the mock_obs switch, not edited). Differences: the TRUTH model and the FIT model may differ.
  * The mock catalogue is drawn with the TRUTH model's own setup (iso, iso_format, ages; the real-data model inputs are
    the same for every setup of a cluster: ridge, zp map, AST windows, radial stars, n_target) through the same
    generator: ctx_truth.model(run, age) -> make(RandomState(seed), mu, E, with_radius=True).
  * The fit uses the FIT model's setup (its refit grid, refine override, runs and age limits) with obs = the mock and
    mock_obs = true.
Mocks (truth runs from select_truths.py -> selection.json):
  WC, WD  known answer, NGC 4147, W truth at the literature-prior centre (16.35, 0.022), 11.0 / 14.5 Gyr
  WE, WF  known answer, NGC 4147, W 12.5 Gyr, E68 0.022, implied mu0 = prior centre -1 sd / +1 sd (nearest 0.01 mu node)
  YN      cross-model, NGC 4147: truth Ying's isochrone (set 10035, 12.4 Gyr) at the prior centre, FIT with W (NGC4147_W)
  YM      cross-model, M30: truth Ying's isochrone (set 21315, 12.4 Gyr) at M30's prior centre, FIT with W (M30_W setup,
          built here with make_lit_setups.py's logic: production M30 W setup + the new grid)
  WM      reverse cross-model, M30: truth W (set 20649, 16.4 Gyr) at M30's prior centre, FIT with Ying's isochrones
          (the M30_yingiso refit setup)
    make_mocks2.py [NAME ...]    -> mock2/<NAME>/{setup.json, runs.txt, age_limits.json, truth.json, mock_obs.csv,
                                    refine/setup_override.json, code}, mock2/<NAME>_refined/code, mock2/M30_W_setup/
README.md and READY are written after the checks (check_mock2.py)."""
import json
import os
import sys

import numpy as np
import pandas as pd

E8 = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
L = f"{E8}/lit_fits"
M2 = f"{L}/mock2"
CODE = f"{L}/mock/code_mock"                     # the first mocks' frozen copy + mock_obs switch (not edited)
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
R = 2.68
RUN_SEED = 20261214
N_RUNS = 150

# FIT/TRUTH setups: name -> (setup dir with setup.json + refine/setup_override.json, runs file, age limits file)
SETUPS = {
    "NGC4147_W": (f"{L}/fits/NGC4147_W", f"{L}/fits/NGC4147_W/runs.txt", f"{L}/fits/NGC4147_W/age_limits.json"),
    "NGC4147_yingiso": (f"{L}/fits/NGC4147_yingiso", f"{L}/fits/NGC4147_yingiso/runs.txt",
                        f"{L}/fits/NGC4147_yingiso/age_limits.json"),
    "M30_W": (f"{M2}/M30_W_setup", f"{M2}/M30_W_setup/runs.txt", f"{M2}/M30_W_setup/age_limits.json"),
    "M30_yingiso": (f"{L}/fits/M30_yingiso", f"{L}/fits/M30_yingiso/runs.txt", f"{L}/fits/M30_yingiso/age_limits.json"),
}
VAR = {"NGC4147": f"{GC}/ngc4147_1000/var/varfeh-182.{{run}}", "M30": f"{GC}/m30_1000/var/varfeh-231.{{run}}"}
MODEL = {"NGC4147_W": "W v1.4", "M30_W": "W v1.4", "NGC4147_yingiso": "Ying's isochrones (Zenodo, iso_ying)",
         "M30_yingiso": "Ying's isochrones (Zenodo, iso_ying)"}
# name -> kind, cluster, truth setup, fit setup (= prior_fit), truth run, age, mu606, E68, seed
MOCKS = {
    "WC": ("known-answer", "NGC4147", "NGC4147_W", "NGC4147_W", 10619, 11.0, 16.35, 0.022, 31_000_011),
    "WD": ("known-answer", "NGC4147", "NGC4147_W", "NGC4147_W", 10161, 14.5, 16.35, 0.022, 31_000_012),
    "WE": ("known-answer", "NGC4147", "NGC4147_W", "NGC4147_W", 10619, 12.5, 16.28, 0.022, 31_000_013),
    "WF": ("known-answer", "NGC4147", "NGC4147_W", "NGC4147_W", 10619, 12.5, 16.43, 0.022, 31_000_014),
    "YN": ("cross-model", "NGC4147", "NGC4147_yingiso", "NGC4147_W", 10035, 12.4, 16.35, 0.022, 31_000_015),
    "YM": ("cross-model", "M30", "M30_yingiso", "M30_W", 21315, 12.4, 14.73, 0.048, 31_000_016),
    "WM": ("cross-model", "M30", "M30_W", "M30_yingiso", 20649, 16.4, 14.73, 0.048, 31_000_017),
}


def make_m30_w():
    """make_lit_setups.py's M30_W, written into mock2/M30_W_setup (fits/M30_W must not be created by this agent)."""
    sys.path.insert(0, L)
    import make_lit_setups as MLS
    cl, prod, over, runs, lim = MLS.FITS["M30_W"]
    old = json.load(open(f"{E8}/fits/{prod}/setup.json"))
    dm, ebv, ref, _, _ = MLS.grids(cl, old)
    s = dict(old, **over, name="M30", dm_grid=dm, ebv_grid=ebv)
    O = f"{M2}/M30_W_setup"
    os.makedirs(f"{O}/refine", exist_ok=True)
    if os.path.exists(f"{O}/setup.json"):
        assert json.load(open(f"{O}/setup.json")) == json.loads(json.dumps(s)), "M30_W_setup differs"
    else:
        json.dump(s, open(f"{O}/setup.json", "w"), indent=1)
    json.dump({"ebv_grid": ref}, open(f"{O}/refine/setup_override.json", "w"))
    open(f"{O}/runs.txt", "w").write(open(runs or f"{E8}/fits/{prod}/runs_all.txt").read())
    open(f"{O}/age_limits.json", "w").write(open(lim or f"{E8}/fits/{prod}/age_limits.json").read())
    yi = json.load(open(f"{L}/fits/M30_yingiso/setup.json"))
    print(f"M30_W_setup: dm {dm} E {ebv} refine {ref}; same grid as M30_yingiso: "
          f"{yi['dm_grid'] == dm and yi['ebv_grid'] == ebv}")


def setup_of(name):
    sys.path.insert(0, CODE)
    from isochronetoolbox.scmd import Setup
    d = SETUPS[name][0]
    base = json.load(open(f"{d}/setup.json"))
    over = json.load(open(f"{d}/refine/setup_override.json"))
    return base, over, Setup(**{k: v for k, v in dict(base, **over).items() if k in Setup.__dataclass_fields__})


def run_samples():
    """One fixed 150-run sample per FIT setup: every truth set number fitted with that setup (and, for the shared M30
    sample, the other M30 truth set if it is in the list) + random runs (seed RUN_SEED)."""
    out = {}
    for fit in sorted({m[3] for m in MOCKS.values()}):
        fr = [int(x) for x in open(SETUPS[fit][1]).read().split()]
        cl = MOCKS[[k for k, m in MOCKS.items() if m[3] == fit][0]][1]
        truths = sorted({m[4] for m in MOCKS.values() if m[1] == cl} & set(fr))
        need = sorted({m[4] for m in MOCKS.values() if m[3] == fit})
        assert set(need) <= set(truths), (fit, need)
        rng = np.random.default_rng([RUN_SEED, len(out)])
        others = sorted(set(fr) - set(truths))
        out[fit] = sorted(rng.choice(others, N_RUNS - len(truths), replace=False).tolist() + truths)
    return out


def main():
    names = sys.argv[1:] or list(MOCKS)
    make_m30_w()
    sys.path.insert(0, CODE)
    from isochronetoolbox.scmd import context
    samples = run_samples()
    ctxs = {}
    for name in names:
        kind, cl, tset, fset, run, age, mu, eb, seed = MOCKS[name]
        D = f"{M2}/{name}"
        os.makedirs(f"{D}/refine", exist_ok=True)
        tb, tov, ts = setup_of(tset)
        fb, fov, fs = setup_of(fset)
        for s in (ts, fs):          # the truth cell is a node of both refine grids
            assert np.abs(s.dm - mu).min() < 1e-9 and np.abs(s.ebv - eb).min() < 1e-9, (name, mu, eb)
        assert any(abs(a - age) < 1e-9 for a in ts.ages), (name, age)
        tlim = {int(k): float(v) for k, v in json.load(open(SETUPS[tset][2])).items()}
        flim = json.load(open(SETUPS[fset][2]))
        assert tlim[run] > age + 1e-6, (name, run, tlim[run])
        if tset not in ctxs:
            ctxs[tset] = context(ts)
        ctx = ctxs[tset]
        _, make = ctx.model(run, age)
        cat = make(np.random.RandomState(seed), mu, eb, with_radius=True)
        df = pd.DataFrame({"v": cat[:, 0], "i": cat[:, 1], "vi": cat[:, 0] - cat[:, 1], "r": cat[:, 2]})
        df.to_csv(f"{D}/mock_obs.csv", index=False, float_format="%.17g")
        back = pd.read_csv(f"{D}/mock_obs.csv")
        rt = float(np.abs(back[["v", "i"]].to_numpy() - cat[:, :2]).max())
        assert rt < 1e-12, rt
        lo, hi = ctx.v_window
        json.dump(dict(fb, obs=f"{D}/mock_obs.csv", mock_obs=True), open(f"{D}/setup.json", "w"), indent=1)
        json.dump(fov, open(f"{D}/refine/setup_override.json", "w"))
        pick = samples[fset]
        assert run in pick
        open(f"{D}/runs.txt", "w").write("".join(f"{r}\n" for r in pick))
        json.dump({str(r): flim[str(r)] for r in pick}, open(f"{D}/age_limits.json", "w"), indent=1)
        for link in (f"{D}/code", f"{M2}/{name}_refined/code"):
            os.makedirs(os.path.dirname(link), exist_ok=True)
            if not os.path.lexists(link):
                os.symlink(CODE, link)
        sys.path.insert(0, L)
        import posterior_lit as PL
        pr = PL.prior_of(cl)
        mu0 = mu - R * eb
        truth = dict(name=name, mock=name, kind=kind, cluster=cl, truth_model=MODEL[tset], fit_model=MODEL[fset],
                     truth_setup=f"{SETUPS[tset][0]}/setup.json", fit_setup=f"{SETUPS[fset][0]}/setup.json",
                     truth_iso=ts.iso, truth_iso_format=ts.iso_format, fit_iso=fs.iso, fit_iso_format=fs.iso_format,
                     truth_run=run, truth_age=age, mu=round(mu, 4), E=round(eb, 4), implied_mu0=round(mu0, 4),
                     implied_mu0_offset_sd=round((mu0 - pr["mu0"]) / pr["mu0_sd"], 3),
                     E_offset_sd=round((eb - pr["E68"]) / pr["E68_sd"], 3),
                     prior_fit=fset, fit_var=VAR[cl], seed=seed, crn_seed=fs.crn_seed, runs=len(pick),
                     truth_run_in_fit=run in pick, truth_run_fit_age_limit=flim.get(str(run)),
                     truth_run_truth_age_limit=tlim[run], fit_age_grid=[min(fs.ages), max(fs.ages)],
                     n_stars=int(len(df)), n_stars_in_window=int(((df.v > lo) & (df.v < hi)).sum()),
                     n_target_real=int(ctx.n_target),
                     prior_centre=dict(mu606=round(pr["mu606"], 4), E68=round(pr["E68"], 4), mu0=round(pr["mu0"], 4),
                                       mu0_sd=round(pr["mu0_sd"], 4), E68_sd=round(pr["E68_sd"], 4)),
                     code=CODE, csv_roundtrip_max_diff=rt, run_seed=RUN_SEED,
                     how_the_mock_enters="../mock/make_mocks.py docstring; STATS.md 4.1, 4.6")
        json.dump(truth, open(f"{D}/truth.json", "w"), indent=1)
        print(f"mock {name} ({kind}, {cl}): truth {tset} run {run} {age} Gyr mu {mu} E {eb} (mu0 {mu0:.4f}, "
              f"{truth['implied_mu0_offset_sd']:+.2f} sd) seed {seed}: {len(df)} stars ({truth['n_stars_in_window']} in "
              f"window, n_target {ctx.n_target}); fit {fset}, runs {len(pick)}, fit age limit of the truth set "
              f"{flim.get(str(run))}")


if __name__ == "__main__":
    main()
