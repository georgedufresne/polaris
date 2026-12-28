"""2D KS against a 4,000,000-star synthetic CMD, as M. Ying's code does (runsCMD.py: TestCMDPAR.sh ... 4000000).

Everything is our pipeline (the frozen code of the fit, its setup, its generator make_scmd_ast with the ridge cut,
the AST errors, the KS at the setup's percentile of |ECDF_obs - ECDF_sim| at the observed stars in the KS window)
except the number of synthetic stars: ~4M instead of as many as observed.

How (Martin's way, vorbin_chi2.py KS_2d.evaluate): one big sCMD per (set, age) is drawn at a reference cell
(mu_ref, E_ref); other (mu, E) are scored by shifting the observed stars by (-(mu - mu_ref), -(E - E_ref)) into
the sCMD's frame ("evi" reddening: mu moves F606W and F814W together, E moves only the colour). To make that
exact for the selection, the sCMD is drawn in a box widened by DMAG in magnitude and DCOL in colour, with the
same ridge (traced through the same n_trace stars of the same trace box, trimmed to the widened window) and
without the exclude box; the fit box and its exclude box are applied after the shift, in the counting. What the
shift does not carry: the AST errors and completeness belong to the reference cell's apparent magnitudes (a
shift of a few hundredths of a mag); checked against exact regeneration (pilot.py).

Counting: ECDF_sim at a point = fraction of sCMD stars strictly below-left of it inside the fit box, from a
cumulative histogram of the sCMD on a fine grid (HC x HM mag), bilinear between the nodes. Exact counting
(exact_cdf) is used to check it. With ~4M stars the interpolation of the ECDF that our ks_2d does
(LinearNDInterpolator on rank2d) and exact counting agree to O(1/N).
"""
from __future__ import annotations

import dataclasses
import json
import os
import sys

import numpy as np

DMAG, DCOL = 0.07, 0.035        # widening of the generated box (>= the shift window + one fine step)
HC, HM = 0.0005, 0.001          # cumulative-histogram grid (colour, F606W)
N4M = 4_000_000


def load(fitdir, override=True):
    """(Setup, context) of a fit directory, with refine/setup_override.json applied (as ks_refine does)."""
    sys.path.insert(0, os.path.join(fitdir, "code"))
    from isochronetoolbox.scmd import Setup, context
    base = json.load(open(os.path.join(fitdir, "setup.json")))
    ov = os.path.join(fitdir, "refine", "setup_override.json")
    if override and os.path.exists(ov):
        base.update(json.load(open(ov)))
    s = Setup(**{k: v for k, v in base.items() if k in Setup.__dataclass_fields__})
    return s, context(s)


class Big:
    """Draws widened big sCMDs of one fit and scores shifted (mu, E) against the observed stars."""

    def __init__(self, ctx):
        self.ctx = ctx
        s = ctx.s
        assert s.cut == "ridge" and s.reddening == "evi", "written for the ridge cut and evi reddening"
        rc = ctx.rcut
        self.rc = rc
        self.box_c, self.box_m = tuple(rc.color_range), tuple(rc.mag_range)
        self.excl = tuple(rc.exclude)
        # the KS window also cuts the sCMD (compare): intersect it with the fit box
        (kc0, kc1), (km0, km1) = s.ks_window
        self.box_c = (max(self.box_c[0], kc0), min(self.box_c[1], kc1))
        self.box_m = (max(self.box_m[0], km0), min(self.box_m[1], km1))
        rw = dataclasses.replace(rc, mag_range=(rc.mag_range[0] - DMAG, rc.mag_range[1] + DMAG),
                                 color_range=(rc.color_range[0] - DCOL, rc.color_range[1] + DCOL),
                                 margin=rc.margin - DMAG, exclude=())
        rw.in_trace_box = rc.in_trace_box          # the same trace sample as the grid's ridge cut
        self.rw = rw
        self.obs = ctx.obs3                          # observed stars in the KS window (colour, F606W)
        self.obs_cdf = ctx.obs3_cdf
        self.q = s.ks_percentile

    def draw(self, run, age, dm, ebv, n=None, seed=None, ast=None):
        """(colour, F606W) of a widened big sCMD at (dm, ebv): ~n stars inside the widened box and ridge width."""
        ctx, s = self.ctx, self.ctx.s
        n = n or int(N4M * self.widen_factor())
        keep = (ctx.rcut, ctx.v_window, ctx.n_target, ctx.ast)
        try:
            ctx.rcut = self.rw
            ctx.v_window = (keep[1][0] - DMAG, keep[1][1] + DMAG)
            ctx.n_target = n
            if ast is not None:
                ctx.ast = ast
            _, make = ctx.model(run, age)
            rs = np.random.RandomState(s.crn_seed if seed is None else seed)
            cat = make(rs, dm, ebv)
        finally:
            ctx.rcut, ctx.v_window, ctx.n_target, ctx.ast = keep
        if cat is None:
            return None
        return np.column_stack([cat[:, 0] - cat[:, 1], cat[:, 0]])

    def widen_factor(self):
        """Approximate ratio of widened-box to fit-box star counts (mag range only; colour widening adds ~nothing)."""
        lo, hi = self.box_m
        return (hi - lo + 2 * DMAG) / (hi - lo)


class Cum:
    """Cumulative counts of one big sCMD (sCMD frame): F(x, y) = # stars with colour < x and F606W < y."""

    def __init__(self, pts):
        c, m = pts[:, 0], pts[:, 1]
        self.c0, self.m0 = c.min() - 2 * HC, m.min() - 2 * HM
        nc = int(np.ceil((c.max() + 2 * HC - self.c0) / HC))
        nm = int(np.ceil((m.max() + 2 * HM - self.m0) / HM))
        ce = self.c0 + HC * np.arange(nc + 1)
        me = self.m0 + HM * np.arange(nm + 1)
        H = np.histogram2d(c, m, bins=[ce, me])[0]
        F = np.zeros((nc + 1, nm + 1))
        F[1:, 1:] = H.cumsum(0).cumsum(1)
        self.F, self.nc, self.nm = F, nc, nm

    def __call__(self, x, y):
        fx = np.clip((np.asarray(x, float) - self.c0) / HC, 0, self.nc)
        fy = np.clip((np.asarray(y, float) - self.m0) / HM, 0, self.nm)
        i = np.minimum(fx.astype(int), self.nc - 1)
        j = np.minimum(fy.astype(int), self.nm - 1)
        tx, ty = fx - i, fy - j
        F = self.F
        return ((1 - tx) * (1 - ty) * F[i, j] + tx * (1 - ty) * F[i + 1, j]
                + (1 - tx) * ty * F[i, j + 1] + tx * ty * F[i + 1, j + 1])

    def rect(self, a, b, c, d):
        """# stars with a < colour < b and c < F606W < d (0 where empty)."""
        a, b, c, d = np.broadcast_arrays(*(np.asarray(v, float) for v in (a, b, c, d)))
        ok = (b > a) & (d > c)
        r = self(b, d) - self(a, d) - self(b, c) + self(a, c)
        return np.where(ok, r, 0.0)


def ks_shifted(big: Big, cum: Cum, ddm, debv, return_n=False, obs=None, obs_cdf=None):
    """KS (setup percentile) of the observed stars against the big sCMD shifted by (ddm, debv) from its reference.

    In the sCMD frame the observed stars sit at (colour - debv, F606W - ddm), and so do the fit box and the
    exclude box. ECDF_sim(obs j) = #(in box, not excluded, colour < c_j, F606W < m_j) / #(in box, not excluded).
    ``obs``/``obs_cdf``: another reference set (KS window) and its rank2d / n, e.g. a bootstrap stand-in for the data."""
    obs = big.obs if obs is None else obs
    obs_cdf = big.obs_cdf if obs_cdf is None else obs_cdf
    x = obs[:, 0] - debv
    y = obs[:, 1] - ddm
    c0, c1 = big.box_c[0] - debv, big.box_c[1] - debv
    m0, m1 = big.box_m[0] - ddm, big.box_m[1] - ddm
    n_box = cum.rect(c0, c1, m0, m1)
    cnt = cum.rect(c0, np.minimum(x, c1), m0, np.minimum(y, m1))
    for (e0, e1), (f0, f1) in big.excl:
        e0, e1, f0, f1 = e0 - debv, e1 - debv, f0 - ddm, f1 - ddm
        a, c = max(c0, e0), max(m0, f0)
        b, d = min(c1, e1), min(m1, f1)
        n_box = n_box - cum.rect(a, b, c, d)
        cnt = cnt - cum.rect(a, np.minimum(x, b), c, np.minimum(y, d))
    d = np.abs(obs_cdf - cnt / n_box)
    ks = float(np.percentile(d, big.q))
    return (ks, float(n_box)) if return_n else ks


def in_fit_box(big: Big, pts, ddm=0.0, debv=0.0):
    """Mask of sCMD stars inside the fit box (and outside its exclude boxes) after a shift (sCMD frame)."""
    c, m = pts[:, 0], pts[:, 1]
    ok = ((c > big.box_c[0] - debv) & (c < big.box_c[1] - debv) & (m > big.box_m[0] - ddm) & (m < big.box_m[1] - ddm))
    for (e0, e1), (f0, f1) in big.excl:
        ok &= ~((c > e0 - debv) & (c < e1 - debv) & (m > f0 - ddm) & (m < f1 - ddm))
    return ok


def exact_cdf(sim, obs):
    """Exact fraction of ``sim`` strictly below-left of each ``obs`` point (check of the histogram counting)."""
    o = np.argsort(sim[:, 0], kind="stable")
    sc, sm = sim[o, 0], sim[o, 1]
    p = np.searchsorted(sc, obs[:, 0], side="left")
    out = np.empty(len(obs))
    for j in range(len(obs)):
        out[j] = np.count_nonzero(sm[:p[j]] < obs[j, 1])
    return out / len(sim)


def ks_exact(big: Big, pts, ref_obs=None, ref_cdf=None):
    """Exact KS of the observed stars (or a reference set) against an sCMD at its own cell (no shift)."""
    obs = big.obs if ref_obs is None else ref_obs
    cdf = big.obs_cdf if ref_cdf is None else ref_cdf
    sim = pts[in_fit_box(big, pts)]
    d = np.abs(cdf - exact_cdf(sim, obs))
    return float(np.percentile(d, big.q)), len(sim)
