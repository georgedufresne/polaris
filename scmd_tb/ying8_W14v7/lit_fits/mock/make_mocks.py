#!/usr/bin/env python3
"""Injection-recovery mocks of NGC 4147 with W as the true model (lit_fits statistics; STATS.md sect. 4).

How the mock enters (decision, STATS.md sect. 4.1): the frozen pipeline builds every MODEL input from the real data
(ASTContext._model_inputs: raw photometry -> colour zero-point map -> ridge traced through the data -> AST windows from
the fit stars, radial distribution from the raw photometry, n_target = the real fit-star count), and every model sCMD is
drawn by make() = make_scmd_ast(), which applies the same processing to the synthetic stars (AST errors/completeness,
binaries, its own ridge traced with the data's settings and the same cut). The mock is ONE such draw at the truth cell
(another seed), i.e. a catalogue already processed exactly like a model, and it replaces the observed stars at the
point where they enter stage 2 and the 2D KS (Context.obs, p_obs, obs3). It is not passed again through the zero-point
map and the ridge cut of the raw-data path: that would cut it twice and add a zero-point "correction" estimated from
noise, so the truth model would no longer be the mock's distribution. Everything on the model side is byte-for-byte the
NGC4147_W refit. Implementation: a copy of the frozen code (mock/code_mock) with one Setup field, mock_obs (default
False), and two lines at the end of ASTContext._model_inputs (after n_target is taken from the real stars):
"if s.mock_obs: obs = pd.read_csv(s.obs)". The diff is mock/code_mock.diff.

    make_mocks.py            -> mock/code_mock/, mock/code_mock.diff, mock/<name>/{setup.json, runs.txt,
                                age_limits.json, truth.json, mock_obs.csv, refine/setup_override.json, code},
                                mock/<name>_refined/code   (README.md and READY are written after the checks)"""
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

L = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits"
M = f"{L}/mock"
FROZEN = "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code"
CODE = f"{M}/code_mock"
FIT = f"{L}/fits/NGC4147_W"
MU, EBV = 16.35, 0.022             # the refine-grid nodes nearest the literature-prior centre (mu606 16.351, E68 0.0223)
MOCKS = {"A": dict(run=10423, age=12.0, seed=31_000_001), "B": dict(run=11249, age=13.5, seed=31_000_002)}
RUN_SEED = 20261211
N_RUNS = 150

PATCH = [
    ("    reddening: str = \"ebv\"                # grid in E(B-V) (band coefficients) or \"evi\":\n",
     "    mock_obs: bool = False                # lit_fits statistics mocks only: after every model input is built from the\n"
     "                                          # real data (ridge, zp map, AST windows, radial stars, n_target), the\n"
     "                                          # observed stars are replaced by the catalogue in `obs` (columns v, i, vi),\n"
     "                                          # a draw of this generator (lit_fits/mock/make_mocks.py)\n"
     "    reddening: str = \"ebv\"                # grid in E(B-V) (band coefficients) or \"evi\":\n"),
    ("        self.n_target = len(o)\n        return obs\n",
     "        self.n_target = len(o)\n        if s.mock_obs:                    # lit_fits mocks: the mock enters where the data do\n"
     "            obs = pd.read_csv(s.obs)\n        return obs\n"),
]


def make_code():
    if os.path.exists(CODE):
        return
    shutil.copytree(FROZEN, CODE, ignore=shutil.ignore_patterns("__pycache__"), symlinks=False)
    p = f"{CODE}/isochronetoolbox/scmd/pipeline.py"
    s = open(p).read()
    for old, new in PATCH:
        assert s.count(old) == 1, old
        s = s.replace(old, new)
    open(p, "w").write(s)
    d = subprocess.run(["diff", "-ru", "-x", "__pycache__", FROZEN, CODE], capture_output=True, text=True).stdout
    open(f"{M}/code_mock.diff", "w").write(d)


def main():
    os.makedirs(M, exist_ok=True)
    make_code()
    sys.path.insert(0, CODE)
    from isochronetoolbox.scmd import Setup, context
    base = json.load(open(f"{FIT}/setup.json"))
    over = json.load(open(f"{FIT}/refine/setup_override.json"))
    s = Setup(**{k: v for k, v in dict(base, **over).items() if k in Setup.__dataclass_fields__})
    ctx = context(s)
    dm = float(s.dm[int(np.argmin(np.abs(s.dm - MU)))])
    eb = float(s.ebv[int(np.argmin(np.abs(s.ebv - EBV)))])
    assert abs(dm - MU) < 1e-9 and abs(eb - EBV) < 1e-9, (dm, eb)
    runs_fit = [int(x) for x in open(f"{FIT}/runs.txt").read().split()]
    lim = json.load(open(f"{FIT}/age_limits.json"))
    truths = sorted(m["run"] for m in MOCKS.values())
    others = sorted(set(runs_fit) - set(truths))
    rng = np.random.default_rng(RUN_SEED)
    pick = sorted(rng.choice(others, N_RUNS - len(truths), replace=False).tolist() + truths)
    print(f"real fit-star count n_target {ctx.n_target}; observed stars in the KS window {len(ctx.obs3)}")
    for name, m in MOCKS.items():
        D = f"{M}/{name}"
        os.makedirs(f"{D}/refine", exist_ok=True)
        assert float(lim[str(m["run"])]) > m["age"] + 1e-6
        _, make = ctx.model(m["run"], m["age"])
        cat = make(np.random.RandomState(m["seed"]), dm, eb, with_radius=True)
        df = pd.DataFrame({"v": cat[:, 0], "i": cat[:, 1], "vi": cat[:, 0] - cat[:, 1], "r": cat[:, 2]})
        df.to_csv(f"{D}/mock_obs.csv", index=False, float_format="%.17g")
        back = pd.read_csv(f"{D}/mock_obs.csv")
        rt = float(np.abs(back[["v", "i"]].to_numpy() - cat[:, :2]).max())   # pandas' default parser: not bit-exact
        assert rt < 1e-12, rt                                                 # (the mock IS the file the pipeline reads)
        lo, hi = ctx.v_window
        setup = dict(base, obs=f"{D}/mock_obs.csv", mock_obs=True)
        json.dump(setup, open(f"{D}/setup.json", "w"), indent=1)
        shutil.copy(f"{FIT}/refine/setup_override.json", f"{D}/refine/setup_override.json")
        open(f"{D}/runs.txt", "w").write("".join(f"{r}\n" for r in pick))
        json.dump({str(r): lim[str(r)] for r in pick}, open(f"{D}/age_limits.json", "w"), indent=1)
        for link in (f"{D}/code", f"{M}/{name}_refined/code"):
            os.makedirs(os.path.dirname(link), exist_ok=True)
            if not os.path.lexists(link):
                os.symlink(CODE, link)
        mu0 = dm - 2.68 * eb
        truth = dict(mock=name, fit="NGC4147_W", truth_run=m["run"], truth_age=m["age"], mu=round(dm, 4),
                     E=round(eb, 4), implied_mu0=round(mu0, 4), seed=m["seed"], crn_seed=s.crn_seed,
                     n_stars=int(len(df)), n_stars_in_window=int(((df.v > lo) & (df.v < hi)).sum()),
                     n_target_real=int(ctx.n_target), runs=len(pick), truth_runs_in_fit=truths,
                     prior_centre=dict(mu606=16.351, E68=0.0223, mu0=16.292),
                     var="/dartfs-hpc/scratch/f007058/emul_W14/gc_v7/ngc4147_1000/var/varfeh-182.{run}",
                     setup_base=f"{FIT}/setup.json", code=CODE, csv_roundtrip_max_diff=rt, how_the_mock_enters="make_mocks.py docstring; STATS.md 4.1")
        json.dump(truth, open(f"{D}/truth.json", "w"), indent=1)
        print(f"mock {name}: run {m['run']} {m['age']} Gyr mu {dm} E {eb} seed {m['seed']}: {len(df)} stars "
              f"({truth['n_stars_in_window']} in the V window); runs {len(pick)}")


if __name__ == "__main__":
    main()
