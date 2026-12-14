#!/usr/bin/env python3
"""T2 step 2: do Ying's Monte Carlo inputs act as labelled? Sensitivities of isochrone morphology to every input at fixed
age, from the across-set scatter of t2/feat_<kind>_<CL>.csv (feat_sets.py), Ying vs W vs DSEP4.

Model: feature = a + sum_i b_i x_i + KTTAU dummies (OLS over the sets of one ensemble at one age), x_i standardised by the
sd of the input in Ying's ensemble of that cluster (so every code's b_i is "mag per 1 sd of the stated prior").
Ying's ensembles: cocoef >= 1 sets (main; his cocoef < 1 half is a separate family, F13) and, separately, cocoef < 1.

  sens.py CL AGE [REFKIND]     CL in M30, M55 (Ying vs W, same cluster priors) or M15 (Ying vs DSEP4 real tracks)
  sens.py montec               [alpha/Fe] = 0 vs > 0 sets of Ying's M55 ensemble (the /montec/ common-block test)
Outputs t2/sens_<CL>_<AGE>.txt/.csv, t2/montec_M55.txt."""
import sys

import numpy as np
import pandas as pd

H = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/hypo"
CONT = ["FeH", "Yprim", "alphafe", "CMIXLA", "FGRY", "FGRZ", "ALPHAE", "ALPHAC", "S1_pp", "S2_He3He3", "S3_He3He4",
        "S4_pC12", "S5_pC13", "S6_pN14", "S7_pO16", "alexcoef", "opalcoef2", "talphacoef", "plascoef", "cocoef"]
FEAT = [("to_c", "TO colour"), ("to_m", "TO F606W"), ("sgb_m", "SGB F606W"), ("gap", "TO-SGB gap"),
        ("ms_c", "MS colour"), ("rgb2.5", "RGB colour M606=2.5"), ("rgb2.5_rel", "RGB(2.5)-TO colour"),
        ("rgb1.5_rel", "RGB(1.5)-TO colour")]


def load(kind, cl, age, coco=None):
    d = pd.read_csv(f"{H}/t2/feat_{kind}_{cl}.csv")
    d = d[(d.age - age).abs() < 1e-6]
    if "err" in d.columns:
        d = d[d.err.isna()]
    d = d.dropna(subset=[f for f, _ in FEAT])
    if coco == "ge1":
        d = d[d.cocoef >= 1.0]
    elif coco == "lt1":
        d = d[d.cocoef < 1.0]
    return d.reset_index(drop=True)


def fit(d, sd, feats=FEAT):
    """OLS; returns {feature: (coef per sd, se, t)} over CONT inputs that vary, plus KTTAU dummies and R^2."""
    cols = [c for c in CONT if d[c].std() > 1e-9]
    X = (d[cols] - d[cols].mean()) / pd.Series(sd)[cols]
    kt = sorted(d.KTTAU.round().unique())
    for k in kt[1:]:
        X[f"KTTAU={int(k)}"] = (d.KTTAU.round() == k).astype(float)
    X.insert(0, "const", 1.0)
    A = X.to_numpy(float)
    out, r2 = {}, {}
    AtA_inv = np.linalg.pinv(A.T @ A)
    for f, _ in feats:
        y = d[f].to_numpy(float)
        b = AtA_inv @ A.T @ y
        res = y - A @ b
        dof = max(len(y) - A.shape[1], 1)
        s2 = res @ res / dof
        se = np.sqrt(np.diag(AtA_inv) * s2)
        out[f] = {c: (b[k], se[k], b[k] / se[k] if se[k] > 0 else np.nan) for k, c in enumerate(X.columns) if c != "const"}
        r2[f] = 1 - res @ res / np.sum((y - y.mean()) ** 2)
        out[f]["_rms"] = (np.sqrt(s2), 0, 0)
    return out, r2, list(X.columns[1:])


def verdict(by, bw, sy, sw, ty, tw):
    if abs(tw) >= 4 and abs(by) < 2 * sy + 0.2 * abs(bw) and abs(ty) < 3:
        return "DEAD in Ying"
    if abs(ty) >= 3 and abs(tw) >= 3 and np.sign(by) != np.sign(bw):
        return "WRONG SIGN"
    if abs(ty) >= 4 and abs(tw) < 2 and abs(by) > 1e-3:
        return "acts only in Ying"
    if abs(ty) >= 3 and abs(tw) >= 3:
        r = by / bw
        if r > 2 or r < 0.5:
            return f"size x{r:.2f}"
        return f"ok (x{r:.2f})"
    return ""


def compare(cl, age, ref):
    ying = load("ying", cl, age, "ge1")
    ylt = load("ying", cl, age, "lt1")
    other = load(ref, cl, age)
    sd = {c: ying[c].std() for c in CONT}
    by, r2y, cy = fit(ying, sd)
    bw, r2w, cw = fit(other, sd)
    bl, r2l, _ = fit(ylt, sd) if len(ylt) > 50 else (None, None, None)
    REF = {"w": "W", "d4": "DSEP4"}[ref]
    L = [f"T2 {cl} {age:.0f} Gyr: sensitivity per 1 sd of the input (sd = Ying's {cl} ensemble), mag; Ying cocoef>=1 "
         f"({len(ying)} sets) vs {REF} ({len(other)} sets); [t] = coef/se; Ying cocoef<1 ({len(ylt)} sets) in braces.",
         "input sd (Ying ensemble): " + ", ".join(f"{c} {sd[c]:.3g}" for c in CONT),
         "KTTAU values: Ying " + str(sorted(ying.KTTAU.round().unique().tolist())) + f", {REF} " +
         str(sorted(other.KTTAU.round().unique().tolist())),
         "R^2 / residual rms (Ying | ref): " + "; ".join(f"{f} {r2y[f]:.3f}/{by[f]['_rms'][0]:.4f} | {r2w[f]:.3f}/{bw[f]['_rms'][0]:.4f}"
                                                        for f, _ in FEAT)]
    rows = []
    for f, lab in FEAT:
        L.append(f"\n## {lab} ({f})")
        L.append(f"{'input':12s} {'Ying':>16s} {REF:>16s} {'Ying coco<1':>12s}  verdict")
        keys = [c for c in cy if c in by[f]] + [c for c in cw if c not in cy and c in bw[f]]
        for c in keys:
            y = by[f].get(c, (np.nan, np.nan, np.nan))
            w = bw[f].get(c, (np.nan, np.nan, np.nan))
            l_ = bl[f].get(c, (np.nan, np.nan, np.nan)) if bl else (np.nan,) * 3
            v = verdict(y[0], w[0], y[1], w[1], y[2], w[2]) if np.all(np.isfinite([y[0], w[0], y[1], w[1]])) else ""
            rows.append(dict(cluster=cl, age=age, ref=REF, feature=f, input=c, ying=y[0], ying_se=y[1], ying_t=y[2],
                             ref_coef=w[0], ref_se=w[1], ref_t=w[2], ying_lt1=l_[0], ying_lt1_t=l_[2], verdict=v))
            if max(abs(y[2]) if np.isfinite(y[2]) else 0, abs(w[2]) if np.isfinite(w[2]) else 0) < 2:
                continue
            L.append(f"{c:12s} {y[0]:+.4f} [{y[2]:+6.1f}] {w[0]:+.4f} [{w[2]:+6.1f}] {{{l_[0]:+.4f}}}  {v}")
    df = pd.DataFrame(rows)
    # response vectors over the colour/magnitude features: which W/DSEP4 input does each Ying input act like?
    F = [f for f, _ in FEAT]
    L.append("\n## Response vectors (coef per sd over the 8 features): cosine(Ying input i, ref input j)")
    sig = lambda b, c: np.array([b[f].get(c, (0, 0, 0))[0] for f in F])
    for c in cy:
        if c.startswith("KTTAU"):
            continue
        vy = sig(by, c)
        if np.max(np.abs([by[f][c][2] for f in F])) < 4:
            continue
        cos = {}
        for c2 in cw:
            if c2.startswith("KTTAU"):
                continue
            vw = sig(bw, c2)
            if np.linalg.norm(vw) < 1e-4 or np.max(np.abs([bw[f][c2][2] for f in F])) < 4:
                continue
            cos[c2] = float(vy @ vw / np.linalg.norm(vy) / np.linalg.norm(vw))
        top = sorted(cos.items(), key=lambda kv: -abs(kv[1]))[:3]
        same = cos.get(c, np.nan)
        L.append(f"{c:12s} |v| {np.linalg.norm(vy):.4f} (ref |v| {np.linalg.norm(sig(bw, c)):.4f}); cos with same input "
                 f"{same:+.2f}; best matches: " + ", ".join(f"{k} {v:+.2f}" for k, v in top))
    tag = f"{cl}_{age:.0f}"
    df.to_csv(f"{H}/t2/sens_{tag}.csv", index=False)
    open(f"{H}/t2/sens_{tag}.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def montec():
    """Ying's M55: inputs' effects in [alpha/Fe] = 0 vs > 0 sets (cocoef >= 1). If LMonteCarlo aliases alphafe's
    storage, the MC multipliers would act only when [alpha/Fe] != 0."""
    L = ["T2 /montec/ test: Ying's M55 ensemble, cocoef >= 1, sensitivity per sd (sd of the whole ensemble) in [a/Fe] = 0 "
         "sets vs [a/Fe] > 0 sets; [t]"]
    for age in (12.0, 14.0):
        d = load("ying", "M55", age, "ge1")
        sd = {c: d[c].std() for c in CONT}
        a0, a1 = d[d.alphafe.abs() < 1e-6], d[d.alphafe > 1e-6]
        b0, _, c0 = fit(a0, sd)
        b1, _, _ = fit(a1, sd)
        L.append(f"\n{age:.0f} Gyr: [a/Fe] = 0: {len(a0)} sets; > 0: {len(a1)} sets")
        for f, lab in FEAT:
            parts = []
            for c in ["CMIXLA", "FeH", "Yprim", "alexcoef", "opalcoef2", "talphacoef", "plascoef", "S1_pp", "S6_pN14",
                      "FGRY", "FGRZ", "ALPHAE", "cocoef"]:
                if c in b0[f] and c in b1[f]:
                    parts.append(f"{c} {b0[f][c][0]:+.4f}[{b0[f][c][2]:+.1f}] / {b1[f][c][0]:+.4f}[{b1[f][c][2]:+.1f}]")
            L.append(f"  {lab}: " + "; ".join(parts))
        # level offset of the [a/Fe] = 0 family at matched inputs: residual of a0 against the a>0 model
        X = d.copy()
    open(f"{H}/t2/montec_M55.txt", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    if sys.argv[1] == "montec":
        montec()
    else:
        compare(sys.argv[1], float(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "w")
