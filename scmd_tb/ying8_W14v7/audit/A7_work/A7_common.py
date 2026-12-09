"""A7 audit helpers: rebuild the observed fit stars exactly as pipeline.ASTContext._model_inputs does (ridge cut,
colour zero-point map, re-cut), for any raw photometry file. Read-only on everything outside audit/."""
import json
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code")
from isochronetoolbox.scmd import Setup                                   # noqa: E402
from isochronetoolbox.scmd.ridge import RidgeCut, Tracer                  # noqa: E402
from isochronetoolbox.scmd.ast import colour_zero_point, centre           # noqa: E402

B = "/dartfs-hpc/scratch/f007058/scmd_tb"
SETUPS = {
    "M15": f"{B}/m15_final_mc_refined/setup.json",
    "47Tuc": f"{B}/tuc_final_mc_refined/setup.json",
    "NGC4147": f"{B}/ying8_W14v7/fits/NGC4147/setup.json",
    "NGC5053": f"{B}/ying8_W14v7/fits/NGC5053/setup.json",
    "NGC5466": f"{B}/ying8_W14v7/fits/NGC5466/setup.json",
    "NGC6362": f"{B}/ying8_W14v7/fits/NGC6362/setup.json",
    "M55": f"{B}/ying8_W14v7/fits/M55/setup.json",
    "M30": f"{B}/ying8_W14v7/fits/M30/setup.json",
}


def setup(cl, **over):
    d = json.load(open(SETUPS[cl]))
    d.update(over)
    return Setup(**{k: v for k, v in d.items() if k in Setup.__dataclass_fields__})


def read_raw(path):
    r = pd.read_csv(path, sep=r"\s+")
    return r


def fit_stars(s, raw_path=None, zp_correct=None, return_all=False):
    """(raw table with columns v, i, vi, x, y [+ corrected], keep mask, rcut, zp map) as the pipeline builds them."""
    r0 = read_raw(raw_path or s.obs_raw)
    raw = pd.DataFrame({"v": r0["Vvega"], "i": r0["Ivega"], "vi": r0["VIvega"], "x": r0["x"], "y": r0["y"]})
    lo, hi = s.sgb_v - s.window_dmag, s.sgb_v + s.window_dmag
    tracer = Tracer(warp=s.ridge_warp, warp_from_turnoff=s.ridge_warp_from_turnoff, smoothing=s.ridge_smoothing)
    args = ((lo, hi), s.ridge_box_color, s.ridge_width, s.ridge_margin, s.ridge_scales, s.ridge_exclude)
    rcut, keep = RidgeCut.from_observed(tracer, raw.vi.values, raw.v.values, *args)
    zpc = s.zp_correct if zp_correct is None else zp_correct
    corr = None
    keep0 = keep.copy()
    raw["v0"], raw["vi0"] = raw["v"].values, raw["vi"].values
    if zpc:
        corr = colour_zero_point(raw, keep, rcut.ridge, s.ast, s.zp_v, s.zp_i, s.zp_ref, s.zp_k)
        raw["v"] = raw["v"] - s.zp_mag_frac * corr
        raw["vi"] = raw["vi"] - corr
        raw["i"] = raw["v"] - raw["vi"]
        rcut, keep = RidgeCut.from_observed(tracer, raw.vi.values, raw.v.values, *args)
    raw["corr"] = corr if corr is not None else 0.0
    raw["keep0"] = keep0
    return raw, keep, rcut


def radius(x, y, guess=(3000.0, 3000.0)):
    xc, yc = centre(np.asarray(x), np.asarray(y), guess, 200.0)
    return np.hypot(np.asarray(x) - xc, np.asarray(y) - yc), (xc, yc)


def robust_sigma(d):
    d = np.asarray(d)
    d = d[np.isfinite(d)]
    return 1.4826 * np.median(np.abs(d - np.median(d))) if len(d) else np.nan
