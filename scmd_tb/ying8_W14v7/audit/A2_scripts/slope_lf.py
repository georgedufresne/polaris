#!/usr/bin/env python3
"""A2 audit (read-only on the fits): at the best-fit cell of a fit, (1) the masses of the fit stars, (2) the main-sequence
luminosity function of the observed fit stars vs sCMDs drawn with different PDMF slopes alpha (everything else as in
the fit: frozen code, setup.json, common random numbers), giving the slope the data prefer for the fit stars, and
(3) the 2D KS at that cell for each alpha (n_target stars, several seeds).
usage: slope_lf.py <fit dir> <run> <age> <mu> <E> <label>   -> prints a report; appends to A2_scripts/slope_lf.csv"""
import json, os, sys, time
import numpy as np, pandas as pd

CODE = "/dartfs-hpc/scratch/f007058/scmd_tb/m15_final_W14v7_1000/code"
sys.path.insert(0, CODE)
from isochronetoolbox.scmd import Setup, context                       # noqa: E402
from isochronetoolbox.scmd.model import ISO_COLUMNS, apparent, read_dsep  # noqa: E402
from isochronetoolbox.scmd.ast import make_scmd_ast                    # noqa: E402
from isochronetoolbox.scmd.pipeline import _window                     # noqa: E402
from isochronetoolbox.scmd.stats import ks_2d                          # noqa: E402

OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/audit/A2_scripts"
ALPHAS = [-2.5, -2.0, -1.75, -1.5, -1.25, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0]


def iso_block(path, age, fmt):
    """Rows of one exact age.  Fixed-width MIST files: binary search on the rows; else a full read."""
    if fmt == "dsep":
        df = read_dsep(path)
    else:
        with open(path, "rb") as fh:
            hdr = 0
            for line in fh:
                if not line.startswith(b"#"):
                    break
                hdr += len(line)
            rl = len(line)
            size = os.path.getsize(path)
            fixed = (size - hdr) % rl == 0
            if fixed:
                n = (size - hdr) // rl
                fh.seek(hdr)
                first = fh.read(rl).split()
                w = len(first)

                def age_at(i):
                    fh.seek(hdr + i * rl)
                    return float(fh.read(rl).split()[1])
                t = age * 1e9

                def first_idx(pred):
                    lo, hi = 0, n
                    while lo < hi:
                        mid = (lo + hi) // 2
                        if pred(age_at(mid)):
                            hi = mid
                        else:
                            lo = mid + 1
                    return lo
                a = first_idx(lambda x: x >= t * (1 - 1e-6))
                b = first_idx(lambda x: x > t * (1 + 1e-6))
                fh.seek(hdr + a * rl)
                d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines())
                return pd.DataFrame(d, columns=ISO_COLUMNS[:w])
        df = pd.read_csv(path, sep=r"\s+", comment="#", header=None)
        df.columns = ISO_COLUMNS[:df.shape[1]]
    ages = np.unique(df["isochrone_age_yr"])
    a = ages[np.argmin(np.abs(ages - age * 1e9))]
    return df[df["isochrone_age_yr"] == a]


def main():
    fit, run, age, mu, E, lab = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
    t0 = time.time()
    js = json.load(open(f"{fit}/setup.json"))
    S = Setup(**{k: v for k, v in js.items() if k in Setup.__dataclass_fields__})
    ctx = context(S)
    t1 = time.time()
    rows = iso_block(S.iso.format(run=run), age, S.iso_format)
    absmag = ctx.absolute(rows)
    mass = rows["initial_mass"].values
    coef = {"F606W": 1.0, "F814W": 0.0} if S.reddening == "evi" else None
    phot = apparent(absmag, mu, E, coef, "F606W")
    V, I = phot["F606W"], phot["F814W"]
    o = np.argsort(mass)
    m, Vs, Is = mass[o], V[o], I[o]
    lo, hi = ctx.v_window
    win = np.where((Vs >= lo - S.pad) & (Vs <= hi + S.pad))[0]
    m_lo, m_hi = m[win[0]:win[-1] + 1].min(), m[win[0]:win[-1] + 1].max()
    c = Vs - Is
    ms_part = Vs > lo                                   # crude: points below the bright edge
    ito = np.argmin(np.where(m < m_hi, c, 9))          # turnoff = bluest point (as MakeTestCMD)
    v_to, m_to = Vs[ito], m[ito]
    # mass at the faint window edge (on the MS, below the turnoff) and at the bright edge (RGB)
    msk = np.arange(len(m)) <= ito
    m_faint = np.interp(hi, Vs[msk][::-1], m[msk][::-1])
    rg = np.arange(len(m)) > ito
    m_bright = np.interp(lo, Vs[rg][::-1], m[rg][::-1]) if rg.any() else np.nan
    print(f"[{lab}] context {t1 - t0:.0f}s; n_target {ctx.n_target}; window F606W {lo:.2f}-{hi:.2f}; alpha used {S.imf_slope}")
    print(f"  masses: drawn {m_lo:.4f}-{m_hi:.4f}; faint window edge {m_faint:.4f}; turnoff {m_to:.4f} (F606W {v_to:.3f}); "
          f"bright window edge (RGB) {m_bright:.4f}")

    obs = ctx.obs3                                      # (colour, F606W) of the fit stars in the KS window
    vcut = v_to + 0.5                                   # main sequence: >= 0.5 mag below the turnoff
    ms_obs = obs[obs[:, 1] > vcut, 1]
    f_ms_obs = len(ms_obs) / len(obs)
    bins = np.arange(vcut, hi + 1e-9, 0.1)
    n_obs, _ = np.histogram(ms_obs, bins)
    res = []
    for a in ALPHAS + ([S.imf_slope] if S.imf_slope not in ALPHAS else []):
        big = make_scmd_ast(np.random.RandomState(S.crn_seed), mass, phot, ctx.ast, ctx.fid, 5 * ctx.n_target, ctx.v_window,
                            S.pad, a, S.binary_fraction, S.martin_sign, S.cut, S.fid_width, rcut=ctx.rcut,
                            errors=S.ast_errors, extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                            extra_sigma_table=S.extra_sigma_table or None)
        p = ctx.points(big)
        p = p[_window(p, S.ks_window)]
        f_ms = np.mean(p[:, 1] > vcut)
        n_mod, _ = np.histogram(p[p[:, 1] > vcut, 1], bins)
        q = (n_mod + 0.5) / (n_mod + 0.5).sum()
        lnL = float((n_obs * np.log(q)).sum())
        ks = []
        for sd in range(3):
            cat = make_scmd_ast(np.random.RandomState(S.crn_seed + sd), mass, phot, ctx.ast, ctx.fid, ctx.n_target,
                                ctx.v_window, S.pad, a, S.binary_fraction, S.martin_sign, S.cut, S.fid_width,
                                rcut=ctx.rcut, errors=S.ast_errors, extra_sigma=(S.extra_sigma_v, S.extra_sigma_i),
                                extra_sigma_table=S.extra_sigma_table or None)
            ks.append(ctx.stage3(cat)["ks_statistic"])
        res.append(dict(label=lab, run=run, age=age, mu=mu, E=E, alpha=a, alpha_used=S.imf_slope, lnL_ms=lnL,
                        f_ms_obs=f_ms_obs, f_ms_mod=f_ms, ks_mean=np.mean(ks), ks_sd=np.std(ks, ddof=1),
                        n_target=ctx.n_target, m_lo=m_lo, m_hi=m_hi, m_faint=m_faint, m_to=m_to, m_bright=m_bright,
                        v_to=v_to, n_ms_obs=len(ms_obs)))
    r = pd.DataFrame(res).sort_values("alpha")
    g = r[r.alpha.isin(ALPHAS)]
    k = int(np.argmax(g.lnL_ms.values))
    sel = g.iloc[max(k - 2, 0):k + 3]
    cf = np.polyfit(sel.alpha, sel.lnL_ms, 2)
    a_best = -cf[1] / (2 * cf[0]); a_err = np.sqrt(-1 / (2 * cf[0])) if cf[0] < 0 else np.nan
    r["alpha_ms_best"], r["alpha_ms_err"] = a_best, a_err
    print(f"  observed: {len(obs)} stars in the KS window, {len(ms_obs)} on the MS (F606W > {vcut:.2f}); f_MS = {f_ms_obs:.4f}")
    print(r[["alpha", "lnL_ms", "f_ms_mod", "ks_mean", "ks_sd"]].to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print(f"  MS luminosity-function slope preferred by the data: alpha = {a_best:+.2f} +- {a_err:.2f} (parabola, dlnL = 0.5)")
    print(f"  total {time.time() - t0:.0f}s")
    f = f"{OUT}/slope_lf.csv"
    r.to_csv(f, mode="a", header=not os.path.exists(f), index=False)


if __name__ == "__main__":
    main()
