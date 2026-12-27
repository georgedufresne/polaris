#!/usr/bin/env python3
"""Setups of the literature-box refits (lit_fits/fits/<FIT>/), changing ONE thing relative to the production fit: the
(mu, E) grid. New grid = union of the production grid and the +-4 sigma literature rectangle of lit_boxes/boxes.csv
(columns grid4_mu606_lo/hi, grid4_E68_lo/hi; S1_boxes rule, after the critic's fixes), on the production 0.01 nodes;
the KS refinement override keeps E steps of 0.001 over the new E range. Everything else (isochrones, runs, age limits,
statistics settings, CRN seed) is copied from the production fit, except where FITS says otherwise (M55A: the
alpha-corrected W sets; M30/M55 Ying-iso: his isochrones, made by tests/convert_ying_iso.py, as NGC4147_yingiso).
    make_lit_setups.py FIT [FIT ...]     (FIT names: see FITS; prints the grids)
Refuses to overwrite an existing setup.json with different grids (restart-safe)."""
import json
import math
import os
import sys

import pandas as pd

E = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7"
L = f"{E}/lit_fits"
GC = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v7"
CODE = "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code"
YING_AGES = json.load(open(f"{E}/fits/NGC4147_yingiso/setup.json"))["ages"]       # his 41 ages, 8-16 Gyr in 0.2

# fit -> (boxes.csv cluster, production fit dir, overrides, runs file, age-limits file)
FITS = {
    "NGC4147_W": ("NGC4147", "NGC4147", {}, None, None),
    "NGC4147_yingiso": ("NGC4147", "NGC4147_yingiso", {}, None, None),
    "NGC5053_W": ("NGC5053", "NGC5053", {}, None, None),
    "NGC5466_W": ("NGC5466", "NGC5466", {}, None, None),
    "M30_W": ("M30", "M30", {}, None, None),
    "M55_W": ("M55", "M55", {}, None, None),
    "M55A_W": ("M55", "M55", {"iso": f"{GC}/iso_m55aw1000/{{run}}/isos/isochrones_example.txt"},
               f"{L}/fits/M55A_W.runs", f"{L}/fits/M55A_W.age_limits.json"),
    "M30_yingiso": ("M30", "M30", {"iso": f"{E}/iso_ying/M30/{{run}}/ying_cmd.{{run}}", "iso_format": "dsep",
                                   "ages": YING_AGES}, f"{L}/fits/M30_yingiso.runs", f"{E}/iso_ying/M30/age_limits_ying.json"),
    "M55_yingiso": ("M55", "M55", {"iso": f"{E}/iso_ying/M55/{{run}}/ying_cmd.{{run}}", "iso_format": "dsep",
                                   "ages": YING_AGES}, f"{L}/fits/M55_yingiso.runs", f"{E}/iso_ying/M55/age_limits_ying.json"),
    # 2026-12-14: one-change pairs for the remaining two clusters with usable Zenodo isochrones (NGC 6362's are defective)
    **{f"{c}_yingiso": (c, c, {"iso": f"{E}/iso_ying/{c}/{{run}}/ying_cmd.{{run}}", "iso_format": "dsep", "ages": YING_AGES},
                        f"{L}/fits/{c}_yingiso.runs", f"{E}/iso_ying/{c}/age_limits_ying.json") for c in ("NGC5053", "NGC5466")},
    # 2026-12-14: real DSEP4 (Monte Carlo on) isochrones of the same 1000 W var sets (ying8_W14v7/d4mc, built by the
    # campaign into /dartfs-hpc/scratch/f007058/ying8_d4mc/<CL>/iso): the W-vs-DSEP4 one-change pairs. Same ages (8-17 Gyr).
    **{f"{c}_D4": (b, b, {"iso": f"/dartfs-hpc/scratch/f007058/ying8_d4mc/{c}/iso/{{run}}/isos/isochrones_example.txt",
                          "iso_format": "mist"}, f"{L}/fits/{c}_D4.runs", f"{L}/fits/{c}_D4.age_limits.json")
       for c, b in (("M30", "M30"), ("M55A", "M55"), ("NGC4147", "NGC4147"), ("NGC5466", "NGC5466"))},
}
# 2026-12-14 (user): every globular-cluster fit in Ying's colour transformation (VandenBerg & Clem 2003 + Sirianni 2005 ACS;
# hypo/HYPO.md T3/T9), NGC 6791 stays MIST. *_WVC / *_D4VC = the W / DSEP4 refits with ONE change, bc -> the cluster's
# V&C table (inputs/bc/bc_vcs_acs_wfc_<CL>.npz, at the mean [Fe/H] and [alpha/Fe] of its var sets).
VC = f"{E}/inputs/bc/bc_vcs_acs_wfc_{{}}.npz"
for _f in ("NGC4147_W", "NGC5053_W", "NGC5466_W", "M30_W", "M55A_W", "M30_D4", "M55A_D4", "NGC4147_D4", "NGC5466_D4"):
    _cl, _prod, _over, _runs, _lim = FITS[_f]
    FITS[_f.replace("_W", "_WVC") if _f.endswith("_W") else _f + "VC"] = (_cl, _prod, dict(_over, bc=VC.format(_f.split("_")[0])), _runs, _lim)
FITS["NGC6362_WVC"] = ("NGC6362", "NGC6362", {"bc": VC.format("NGC6362")}, None, None)
# 2026-12-17 (user: "let's try those 3"): tests 2 and 3, each M30_WVC with ONE change of isochrones (compare/ymatch):
# M30_WYM = W with Ying's Z and alexcoef frozen at 1.0; M30_D4F = DSEP4 Monte Carlo on, Ying's Z, alexcoef/opalcoef2/cocoef
# 1.0, 52 masses (0.66-0.82 every 0.01). Runs and age limits written by driver/run_tests23.sh.
_Y = f"{L}/compare/ymatch"
BOX_ONLY = {"M30_WYM", "M30_D4F"}   # Ying's box (production M30 grid) instead of the literature grid: ~1/3 the cost
FITS["M30_WYM"] = ("M30", "M30", {"bc": VC.format("M30"), "iso": f"{_Y}/iso_wym/{{run}}/isos/isochrones_example.txt"},
                   f"{L}/fits/M30_WYM.runs", f"{L}/fits/M30_WYM.age_limits.json")
FITS["M30_D4F"] = ("M30", "M30", {"bc": VC.format("M30"), "iso": "/dartfs-hpc/scratch/f007058/ying8_d4mc/M30_fine/iso/{run}/isos/isochrones_example.txt"},
                   f"{L}/fits/M30_D4F.runs_ok", f"{L}/fits/M30_D4F.age_limits.json")
# 2026-12-19 (user: "redownload the age head ... then do another test"): the age-head v8 test (compare/agehead_v8), each
# the M30_WVC setup on Ying's box (as M30_WYM/D4F) on the 60 fine-mass DSEP4 sets, ONE change of isochrones:
# M30_W8B = production W (interim flow + age head v7), M30_W8H = interim flow + age head v8, M30_W8E = W ext + v8.
# v8 files: isochrones_bottomfix.txt = the generated file minus the bottom-of-MS mass plateau (fix_bottom.py; the
# plateau's zero-width first mass step made binary companions below it inf -> the AST lookup crashed at old ages).
_A = f"{L}/compare/agehead_v8"
BOX_ONLY |= {"M30_W8B", "M30_W8H", "M30_W8E"}
for _n, _t, _iso in (("M30_W8B", "b7", f"{GC}/iso_m30w1000/{{run}}/isos/isochrones_example.txt"),
                     ("M30_W8H", "h8", f"{_A}/iso_h8/{{run}}/isos/isochrones_bottomfix.txt"),
                     ("M30_W8E", "e8", f"{_A}/iso_e8/{{run}}/isos/isochrones_bottomfix.txt")):
    FITS[_n] = ("M30", "M30", {"bc": VC.format("M30"), "iso": _iso}, f"{_A}/runs_ok.txt", f"{_A}/age_limits_{_t}.json")
_S = "/dartfs-hpc/scratch/f007058/scmd_tb"
FITS.update({   # M15 and 47 Tuc: production dirs outside ying8 (absolute base dirs; full run lists before refinement drops)
    "M15_WVC": ("M15", f"{_S}/m15_final_W14v7_1000", {"bc": VC.format("M15")}, f"{_S}/m15_final_W14v7_1000/runs_all.txt",
                f"{_S}/m15_final_W14v7_1000/m15_age_limits.json"),
    "M15_D4VC": ("M15", f"{_S}/m15_final_mc", {"bc": VC.format("M15")}, f"{_S}/m15_final_mc/runs.txt",
                 f"{_S}/m15_final_mc/m15_age_limits_d4mc.json"),
    "47Tuc_WVC": ("47Tuc", f"{_S}/tuc_final_W14v7", {"bc": VC.format("47Tuc")}, f"{_S}/tuc_final_W14v7/runs.txt",
                  f"{_S}/tuc_final_W14v7/tuc_age_limits_W14v7.json"),
    "47Tuc_D4VC": ("47Tuc", f"{_S}/tuc_final_mc", {"bc": VC.format("47Tuc")}, f"{_S}/tuc_final_mc/runs.txt",
                   f"{_S}/tuc_final_mc/tuc_age_limits_d4mc.json"),
})


# 2026-12-19 (user: "let's then redo all the clusters ... with W ext + v8"; Z: "Ying's Z for his sets"): the standard
# W fits (MIST colours, literature grids) with W ext + age head v8 isochrones from emul_W14/gc_v8 (gen_gc_iso_v8.py: z-factor
# 1.0 for Ying's sets, 1.121 for 47 Tuc; jump guard + bottom-plateau drop), ONE change vs the W v1.4 fits: the isochrones.
# Runs = complete sets that pass check_v8.py; age limits from age_limits_W.py. M15: ages 8-17 (production 10-16 hit its top).
_V8 = "/dartfs-hpc/scratch/f007058/emul_W14/gc_v8"
for _n, _cl, _base, _key in (("M30_W8", "M30", "M30", "m30w1000"), ("M15_W8", "M15", f"{_S}/m15_final_W14v7_1000", "m15w1000"),
                             ("M55A_W8", "M55", "M55", "m55aw1000"), ("NGC4147_W8", "NGC4147", "NGC4147", "ngc4147w1000"),
                             ("NGC5053_W8", "NGC5053", "NGC5053", "ngc5053w1000"), ("NGC5466_W8", "NGC5466", "NGC5466", "ngc5466w1000"),
                             ("NGC6362_W8", "NGC6362", "NGC6362", "ngc6362w1000"), ("47Tuc_W8", "47Tuc", f"{_S}/tuc_final_W14v7", "47tuc")):
    _ov = {"iso": f"{_V8}/iso_{_key}/{{run}}/isos/isochrones_example.txt"}
    if _n == "M15_W8":
        _ov["ages"] = [round(8.0 + 0.1 * _i, 1) for _i in range(91)]
    FITS[_n] = (_cl, _base, _ov, f"{_V8}/runs_ok_{_key}.txt", f"{_V8}/age_limits_{_key}.json")


# 2026-12-19 (user: "let's also test out CONF1DENCE-H ... make isochrone for M30"; "do the M30 remake with emulator H as the
# priority"; "at least 16 to 32 draws per point"): H v1.4 isochrones (emul_W14/gc_h8/gen_gc_iso_h.py: the gc_v8 backbone
# and masses, H's median of 32 draws per point, Ying's Z).
#   M30_H8S / M30_W8S: H / W ext + v8 on the 60 fine-mass DSEP4 sets, Ying's box, the M30_WVC setup (as M30_W8E/M30_D4F);
#   M30_H8: all M30 sets, the standard literature-grid MIST fit (= M30_W8 with H isochrones).
_H8 = "/dartfs-hpc/scratch/f007058/emul_W14/gc_h8"
BOX_ONLY |= {"M30_H8S", "M30_W8S"}
FITS["M30_H8S"] = ("M30", "M30", {"bc": VC.format("M30"), "iso": f"{_H8}/iso_m30w1000/{{run}}/isos/isochrones_example.txt"},
                   f"{_H8}/runs_ok_m30s60.txt", f"{_H8}/age_limits_m30s60.json")
FITS["M30_W8S"] = ("M30", "M30", {"bc": VC.format("M30"), "iso": f"{_V8}/iso_m30w1000/{{run}}/isos/isochrones_example.txt"},
                   f"{_H8}/runs_ok_m30s60_w.txt", f"{_H8}/age_limits_m30s60_w.json")
FITS["M30_H8"] = ("M30", "M30", {"iso": f"{_H8}/iso_m30w1000/{{run}}/isos/isochrones_example.txt"},
                  f"{_H8}/runs_ok_m30w1000.txt", f"{_H8}/age_limits_m30w1000.json")
# 2026-12-25 (user: "i want a 1000 grid on this"): M30_VCW8 = M30_W8 with ONE change, Ying's colour system (the cluster V&C
# table, as M30_W8S) instead of MIST, on the literature grid, all sets: the missing rung between M30_W8S (V&C, Ying's box,
# 12.38) and M30_W8 (MIST, literature grid, 16.56) -- does the colour table or the wider grid open the old corner?
FITS["M30_VCW8"] = ("M30", "M30", {"bc": VC.format("M30"), "iso": f"{_V8}/iso_m30w1000/{{run}}/isos/isochrones_example.txt"},
                    f"{_V8}/runs_ok_m30w1000.txt", f"{_V8}/age_limits_m30w1000.json")
# 2026-12-25 (user: "do the 1000 set grid ... make sure it's his box"; "His isochrones stop at 16.0"): M30_VCBOX = Ying's
# recipe with our isochrones, all sets: W ext + v8 (Ying's Z), his colour system (V&C), his box (the production M30 grid,
# mu606 14.60-14.90, E 0-0.10) and his ages (8.0-16.0 every 0.2). The 1000-set version of M30_W8S (60 sets: 12.38).
# (M30_VCW8, the literature-grid version, was stopped on request before any unit finished.)
BOX_ONLY.add("M30_VCBOX")
FITS["M30_VCBOX"] = ("M30", "M30", {"bc": VC.format("M30"), "iso": f"{_V8}/iso_m30w1000/{{run}}/isos/isochrones_example.txt",
                                    "ages": YING_AGES}, f"{_V8}/runs_ok_m30w1000.txt", f"{_V8}/age_limits_m30w1000.json")
# 2026-12-25 (user: "Full refit of M30_VCBOX at the 99th percentile ... let's do this"): M30_VCBOX99 = M30_VCBOX with the
# 2D-KS statistic at the 99th percentile of |ECDF diff| (Martin's vorbin_chi2.py: np.partition(delta_ecdf, int(0.99 n)))
# instead of our 95th: grid, refinement, a new bootstrap null and the posterior, all at 99. Nothing else changes.
BOX_ONLY.add("M30_VCBOX99")
FITS["M30_VCBOX99"] = ("M30", "M30", dict(FITS["M30_VCBOX"][2], ks_percentile=99.0), FITS["M30_VCBOX"][3], FITS["M30_VCBOX"][4])
# 2026-12-26 (user: "with NGC 5053 let's again use the binary fraction and imf from the papers beneath the ying galactic globular
# cluster paper. 1000 . then using his grid space with his colorus and see how well we can replicated p99 ks as well"):
# NGC5053_VCBOX99 = M30_VCBOX99's recipe for NGC 5053: W ext + v8 (Ying's Z), V&C colours, his box (the production NGC5053
# grid = his global_var.py define_range: mu606 16.1-16.4, E 0-0.03), his ages 8.0-16.0, KS at the 99th percentile, all sets.
# Binary 0.073 = Milone+2012 Table 2 WFC field f(q>0.5) 0.073 +- 0.005; PDMF -1.26 = Ebrahimi+2020 Table 4 global (0.2-0.8
# Msun) -1.26 +- 0.04 (both = his global_var.py; audit A1/A2). Set explicitly although the production setup already has them.
BOX_ONLY.add("NGC5053_VCBOX99")
FITS["NGC5053_VCBOX99"] = ("NGC5053", "NGC5053", {"bc": VC.format("NGC5053"), "iso": f"{_V8}/iso_ngc5053w1000/{{run}}/isos/isochrones_example.txt",
                                                  "ages": YING_AGES, "ks_percentile": 99.0, "imf_slope": -1.26, "binary_fraction": 0.073},
                           f"{_V8}/runs_ok_ngc5053w1000.txt", f"{_V8}/age_limits_ngc5053w1000.json")
# 2026-12-27 (user: "let's now do the rest of the clusters ... Let's do M15 and M55 and NGC 4147 ... with the other stuff the
# colours the same ... look beyond the paper for like binary fraction and imf, then make sure were taking his box with age,
# distance redenning"): the NGC5053_VCBOX99 recipe on three more clusters. W ext + v8 (Ying's Z), the cluster's V&C table, his
# box (his global_var.py define_range), his ages 8.0-16.0, KS at the 99th percentile, all 1000 sets. Binary fraction and PDMF
# from the papers his paper cites (audit A1/A2), not his table:
#   M15: binary 0.017 = Milone+2012 Table 2 NGC 7078 WFC f(q>0.5) 0.017 +- 0.003 (his 0.013 is the NGC 7089/M2 row below it);
#        PDMF -1.00 = Ebrahimi+2020 NGC 7078 global -1.00 +- 0.04 (his Table 5 cites Paust+2010, which has no M15; his code
#        uses -0.99 only because his sampler divides by alpha + 1). Box mu606 15.3-15.6, E 0.08-0.15 (= his M15
#        outchi2_2dks_rerun file's range); the M15 production grid (15.15-15.60, E 0-0.12) is not his box, hence BOX_GRID.
#   M55: binary 0.040 = Milone+2012 NGC 6809 WFC 0.040 +- 0.003; PDMF -0.83 = Ebrahimi+2020 NGC 6809 -0.83 +- 0.07 (both = his).
#        Sets: M55A (his M55 sets with [alpha/Fe] + 0.2, i.e. his Table 4 N(0.40, 0.10); his own files have ~0.2), as M55A_W8:
#        the only M55 sets with W8 isochrones and a V&C table. Box 13.8-14.1, E 0.08-0.15 (= production grid).
#   NGC 4147: binary 0.029 = Milone+2012 WFC 0.029 +- 0.005; PDMF +0.03 = Sollima & Baumgardt 2017 Table 1 +0.03 +- 0.05
#        (both = his). Box 16.2-16.5, E 0-0.03 (= production grid).
BOX_GRID = {"M15_VCBOX99": ([15.3, 15.605, 0.01], [0.08, 0.1525, 0.01], [0.08, 0.1505, 0.001])}   # fit -> dm, E, refine E
for _n, _base, _key, _bc, _imf, _bin in (("M15_VCBOX99", f"{_S}/m15_final_W14v7_1000", "m15w1000", "M15", -1.00, 0.017),
                                         ("M55A_VCBOX99", "M55", "m55aw1000", "M55A", -0.83, 0.040),
                                         ("NGC4147_VCBOX99", "NGC4147", "ngc4147w1000", "NGC4147", 0.03, 0.029)):
    BOX_ONLY.add(_n)
    FITS[_n] = (_n.split("_")[0].replace("M55A", "M55"), _base,
                {"bc": VC.format(_bc), "iso": f"{_V8}/iso_{_key}/{{run}}/isos/isochrones_example.txt", "ages": YING_AGES,
                 "ks_percentile": 99.0, "imf_slope": _imf, "binary_fraction": _bin},
                f"{_V8}/runs_ok_{_key}.txt", f"{_V8}/age_limits_{_key}.json")


def nodes(lo, hi, step):
    """Outward-rounded [lo, hi] on multiples of step."""
    return math.floor(lo / step + 1e-6) * step, math.ceil(hi / step - 1e-6) * step


def grids(cl, old):
    b = pd.read_csv(f"{E}/lit_boxes/boxes.csv")
    r = b[b.cluster == cl].iloc[0]
    o_dm = (old["dm_grid"][0], old["dm_grid"][0] + 0.01 * round((old["dm_grid"][1] - old["dm_grid"][0]) / 0.01 - 0.5))
    o_e = (old["ebv_grid"][0], old["ebv_grid"][0] + 0.01 * round((old["ebv_grid"][1] - old["ebv_grid"][0]) / 0.01 - 0.5))
    d0, d1 = nodes(min(o_dm[0], r.grid4_mu606_lo), max(o_dm[1], r.grid4_mu606_hi), 0.01)
    e0, e1 = nodes(min(o_e[0], max(r.grid4_E68_lo, 0.0)), max(o_e[1], r.grid4_E68_hi), 0.01)
    e0 = max(e0, 0.0)
    return ([round(d0, 2), round(d1 + 0.005, 3), 0.01], [round(e0, 2), round(e1 + 0.0025, 4), 0.01],
            [round(e0, 2), round(e1 + 0.0005, 4), 0.001], o_dm, o_e)


def main():
    for fit in sys.argv[1:]:
        cl, prod, over, runs, lim = FITS[fit]
        base = prod if prod.startswith("/") else f"{E}/fits/{prod}"
        old = json.load(open(f"{base}/setup.json"))
        dm, ebv, ref, o_dm, o_e = grids(cl, old)
        if fit in BOX_ONLY:                      # tests 2/3: Ying's box only (the production M30 grid), E refined at 0.001
            dm, ebv, ref = list(old["dm_grid"]), list(old["ebv_grid"]), [old["ebv_grid"][0], round(old["ebv_grid"][1] - 0.002, 4), 0.001]
        if fit in BOX_GRID:                      # 2026-12-27: Ying's box when the production grid is not his box (M15)
            dm, ebv, ref = (list(x) for x in BOX_GRID[fit])
        s = dict(old, **over, name=fit.split("_")[0], dm_grid=dm, ebv_grid=ebv)
        O = f"{L}/fits/{fit}"
        os.makedirs(f"{O}/refine", exist_ok=True)
        os.makedirs(f"{O}/logs", exist_ok=True)
        p = f"{O}/setup.json"
        if os.path.exists(p):
            cur = json.load(open(p))
            assert cur["dm_grid"] == dm and cur["ebv_grid"] == ebv, f"{fit}: existing setup has other grids"
        else:
            json.dump(s, open(p, "w"), indent=1)
        json.dump({"ebv_grid": ref}, open(f"{O}/refine/setup_override.json", "w"))
        if not os.path.lexists(f"{O}/code"):
            os.symlink(CODE, f"{O}/code")
        src_runs = runs or f"{base}/runs_all.txt"
        src_lim = lim or f"{base}/age_limits.json"
        # 2026-12-23: an EMPTY runs.txt left by a failed earlier attempt is replaced (M30_H8 ran with 0 sets on 12-23)
        if not os.path.exists(f"{O}/runs.txt") or not open(f"{O}/runs.txt").read().split():
            open(f"{O}/runs.txt", "w").write(open(src_runs).read())
        if not os.path.exists(f"{O}/age_limits.json"):
            open(f"{O}/age_limits.json", "w").write(open(src_lim).read())
        n = len(open(f"{O}/runs.txt").read().split())
        if n == 0:
            sys.exit(f"{fit}: no runs in {O}/runs.txt (source {src_runs})")
        nd = round((dm[1] - dm[0]) / 0.01 - 0.5) + 1
        ne = round((ebv[1] - ebv[0]) / 0.01 - 0.5) + 1
        no = (round((o_dm[1] - o_dm[0]) / 0.01) + 1) * (round((o_e[1] - o_e[0]) / 0.01) + 1)
        print(f"{fit}: dm {dm} E {ebv} refine E {ref}; {nd}x{ne} = {nd * ne} cells per (run, age) "
              f"(production {o_dm[0]:.2f}-{o_dm[1]:.2f} x {o_e[0]:.2f}-{o_e[1]:.2f} = {no}); runs {n}")


if __name__ == "__main__":
    main()
