#!/usr/bin/env python3
"""Literature-age tables (PNG) in the style of ../age_table.py, laid out like Ying et al. 2025 (ApJ 987, 52) Table 7:
Cluster | Age (Gyr) | [Fe/H] | Distance modulus | Reddening | Method (Source).
Per cluster: Ying 2025 rows (2D KS, Voronoi, DEB), our fits (isochrones, number of MC sets), then the literature by year.
Reads only lit_ages.csv (built by S2_scripts/build_rows.py from the L1-L9 reports, Ying's Table 7 and our fit dirs).
    lit_ages_table.py -> lit_ages_table_1.png ... _4.png, lit_ages_table_ngc6791.png, lit_ages_refs.png (this folder)"""
import csv
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, RULE, BAND = "#1a1a1a", "#5f5e5a", "#d9d8d4", "#f4f3f0"   # as age_table.py
LABEL = {"M15": "NGC 7078 (M15)", "M30": "NGC 7099 (M30)", "M55": "NGC 6809 (M55)", "NGC 4147": "NGC 4147",
         "NGC 5053": "NGC 5053", "NGC 5466": "NGC 5466", "47 Tuc": "NGC 104 (47 Tuc)", "NGC 6362": "NGC 6362",
         "NGC 6791": "NGC 6791"}
PAGES = [["M15", "M30"], ["M55", "NGC 4147"], ["NGC 5053", "NGC 5466"], ["47 Tuc", "NGC 6362"]]
FS = 10.0          # table text size (pt)
ROW_IN = 0.30      # row height (inches)
W_IN = 17.0        # figure width (inches)
XS = [0.006, 0.098, 0.250, 0.320, 0.468, 0.612]   # Cluster, Age, [Fe/H], Distance, Reddening, Method (Source)
COLS = ["Cluster", "Age (Gyr)", "[Fe/H]", "Distance modulus", "Reddening", "Method (Source)"]

NOTE_LETTER = {
    "a": "NGC 5053: Ying's published 2D-KS row is reproduced by his fiducial-line file (χ² to a fiducial line); his complete 2D-KS "
         "file gives 11.93 ± 0.53 Gyr, [Fe/H] -2.18, μ606 16.34 (audit F03).",
    "b": "47 Tuc and M15: Ying's published 2D-KS rows cannot be reproduced from any 2D-KS output in his files "
         "(on-disk runs: 47 Tuc ~13.3-13.5 Gyr with a non-paper set-up; M15 14.2-14.8 or ~11.3 Gyr) (audit F24, F25).",
    "d": "M55: Ying's age is held young by his E ≥ 0.08 box floor; his own wide-box run gives 14.12 ± 1.61 Gyr (audit F06).",
    "g": "NGC 6791, Dufresne et al. 2026: the paper text writes \"(m-M)_V = 13.333 ± 0.058\" (l.34, 898); the fitted modulus is the "
         "apparent Gaia G modulus of the pipeline (audit A3 F10), so it is shown here as (m-M)_G.",
    "e": "Box-corner / age-ceiling fit: the posterior piles on the μ606 box bottom and the grid's top age, so this is not a "
         "measurement (audit F01, F06).",
}


def tex(s):
    """Cell text -> matplotlib text with mathtext for the kinds of modulus and extinction."""
    reps = [("(m-M)_F606W", r"$(m-M)_{606}$"), ("(m-M)_606", r"$(m-M)_{606}$"), ("(m-M)_814", r"$(m-M)_{814}$"),
            ("(m-M)_V", r"$(m-M)_V$"), ("(m-M)_G", r"$(m-M)_G$"), ("(m-M)", r"$(m-M)$"), ("mu606", r"$\mu_{606}$"),
            ("mu0", r"$\mu_0$"), ("A_V", r"$A_V$"), ("A_G", r"$A_G$"), ("A_BP", r"$A_{BP}$"), ("A_RP", r"$A_{RP}$"), ("M_V", r"$M_V$"), ("chi2", r"$\chi^2$")]
    rmap = dict(reps)                # one pass, longest token first, so "(m-M)" does not re-match inside "(m-M)_V"
    pat = "|".join(re.escape(a) for a, _ in sorted(reps, key=lambda t: -len(t[0])))
    s = re.sub(pat, lambda m: rmap[m.group(0)], s)
    parts = s.split("$")             # typographic minus outside the math segments
    return "$".join(minus(p) if k % 2 == 0 else p for k, p in enumerate(parts))


def minus(p):
    """Typographic minus for signs and colour indices only (not in names such as Marin-Franch or BASE-9)."""
    p = re.sub(r"(?<![A-Za-z])-(?=\d)", "−", p)
    return re.sub(r"\(([A-Za-z0-9]+)-([A-Za-z0-9]+)\)", lambda m: f"({m.group(1)}−{m.group(2)})", p)


def load():
    with open(os.path.join(HERE, "lit_ages.csv")) as fh:
        return list(csv.DictReader(fh))


def age_cell(r):
    m = r["mark"]
    s = tex(r["disp_age"])
    if r["group"] in ("ying", "ours", "ours_mock", "ours_paper") and m:
        return s + rf"$^{{\rm {m}}}$"
    return s + (f" {m}" if m else "")


def draw(rows, title, notes, out):
    """One table PNG: rows grouped by cluster (banding per cluster), rule between own and literature rows."""
    nrow = len(rows)
    nnote = len(notes)
    head = 1.9
    fig_h = ROW_IN * (nrow + head + 0.8) + 0.205 * nnote + 0.3
    fig = plt.figure(figsize=(W_IN, fig_h))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    top = fig_h / ROW_IN            # y in row units, from the bottom
    ax.set_ylim(0, top)
    ax.text(XS[0], top - 0.75, title, fontsize=14, weight="bold", color=INK, va="center")
    y0 = top - 1.75
    for x, c in zip(XS, COLS):
        ax.text(x, y0, c, fontsize=FS + 0.5, weight="bold", color=INK, va="center")
    ax.plot([0.003, 0.997], [y0 - 0.5] * 2, color=INK, lw=1)
    group, prev_cl, prev_g = -1, None, None
    for i, r in enumerate(rows):
        y = y0 - 1 - i
        first = r["cluster"] != prev_cl
        if first:
            group += 1
            if i:
                ax.plot([0.003, 0.997], [y + 0.5] * 2, color=MUTED, lw=0.9)
        elif r["group"] == "lit" and prev_g != "lit":
            ax.plot([XS[1] - 0.004, 0.997], [y + 0.5] * 2, color=RULE, lw=0.9)
        if group % 2 == 1:
            ax.add_patch(plt.Rectangle((0.003, y - 0.5), 0.994, 1.0, color=BAND, zorder=0, lw=0))
        own = r["group"] != "lit"
        cells = [LABEL[r["cluster"]] if first else "", age_cell(r), tex(r["disp_feh"]) if r["disp_feh"] else "",
                 tex(r["disp_dist"]), tex(r["disp_red"]), tex(r["disp_meth"])]
        for j, (x, v) in enumerate(zip(XS, cells)):
            col = INK
            if j == 5 and not own:
                col = MUTED
            if v in ("—", "NA"):
                col = MUTED
            ax.text(x, y, v, fontsize=FS, color=col, va="center", weight="bold" if j == 0 else "normal")
        prev_cl, prev_g = r["cluster"], r["group"]
    yb = y0 - 0.5 - nrow
    ax.plot([0.003, 0.997], [yb] * 2, color=INK, lw=1)
    for k, t in enumerate(notes):
        ax.text(XS[0], yb - 0.55 - k * 0.205 / ROW_IN, tex(t), fontsize=9.0, color=MUTED, va="center")
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print(out, nrow, "rows")


COMMON = [
    "Ying et al. 2025 (ApJ 987, 52, Table 7; identical in arXiv v1) and our rows: distance modulus = apparent F606W modulus "
    "μ606 = μ0 + A606, reddening = E(F606W−F814W); his Table 4 labels them μ and E(V−I).",
    "Other rows give the kind in the cell: (m-M)_V apparent V modulus, mu0 true modulus, (m-M)_606 / (m-M)_814 apparent ACS "
    "moduli, d distance; E(B-V), E(606-814), A_V as published. Errors as published (stat ± sys where two are given).",
    "Our rows: sCMD 2D KS, strict posterior mean ± sd; isochrones and number of Monte Carlo sets in brackets; boxes: M15 Ying "
    "Table 4 box (Ying-isochrone fit whole grid), 47 Tuc D17 (μ606 ≤ 13.45), others whole grid; [Fe/H] posterior.",
    "†  cited in Ying et al. 2025 Table 7     *  relative age (normalized, or scaled with Marín-Franch et al. 2009's D07 "
    "12.8 Gyr zero point)     c  compilation of other rows     u  not read in the original (secondary source)",
]


def page_notes(clusters, rows):
    letters = sorted({ch for r in rows if r["group"] in ("ying", "ours", "ours_paper") and r["mark"] for ch in r["mark"]})
    return COMMON + [f"{k}  {NOTE_LETTER[k]}" for k in letters if k in NOTE_LETTER]


def main():
    allrows = [r for r in load() if r["in_png"] == "True"]
    outs = []
    for n, cls in enumerate(PAGES, 1):
        rows = [r for r in allrows if r["cluster"] in cls]
        rows.sort(key=lambda r: cls.index(r["cluster"]))      # stable: keeps the CSV order within a cluster
        out = os.path.join(HERE, f"lit_ages_table_{n}.png")
        draw(rows, f"Globular-cluster ages: Ying et al. 2025, our sCMD fits and the literature ({n}/{len(PAGES)})",
             page_notes(cls, rows), out)
        outs.append(out)
    rows = [r for r in allrows if r["cluster"] == "NGC 6791"]
    if rows:
        notes = [
            "Dufresne et al. 2026 (this group, real Gaia DR3 stars) and our rows: distance = apparent Gaia G modulus, reddening = "
            "E(B-V) with the code's A_G 2.740, A_BP 3.374, A_RP 2.035 per E(B-V).",
            "g  " + NOTE_LETTER["g"],
            "m  Our three rows fit the DSEP 8.3 Gyr mock CMD (mock-recovery test; strict posterior), not the real stars. OG "
            "isochrones: Monte Carlo physics off per the audit; DSEP3 (dsepX_fixed): physics on.",
            "Other rows give the kind in the cell ((m-M)_V apparent V, mu0 true modulus, d distance). Errors as published. "
            "NGC 6791 is not in Ying et al. 2025.",
            "u  not read in the original (secondary source: mostly the Wu et al. 2014 compilation)     Bedin 2005/2008 WD ages "
            "are superseded by ²²Ne physics; catalogue NN ages are unreliable for this cluster.",
        ]
        out = os.path.join(HERE, "lit_ages_table_ngc6791.png")
        draw(rows, "NGC 6791 ages: Dufresne et al. 2026, our mock-recovery fits and the literature", notes, out)
        outs.append(out)
    outs.append(refs(load()))
    return outs


def best_source(srcs):
    """The fullest reference string: prefer ones with a journal or arXiv id, not marked 'from memory'."""
    def score(s):
        return (2 * ("arXiv" in s or "astro-ph" in s) + bool(re.search(r"\b(ApJ|AJ|A&A|MNRAS|PASP|AcA|JCAP|RAA|Nature|ApJL|A&AS)\b", s))
                - 2 * ("memory" in s), len(s))
    return max(srcs, key=score)


def bibliography(rows):
    bib = {}
    for r in rows:
        if r["group"] != "lit" and r["short_ref"] != "Ying+2025" and r["group"] != "ours_paper":
            continue
        bib.setdefault(r["short_ref"], []).append(r["source"])
    out = {}
    for k, v in bib.items():
        s = best_source(v)
        s = re.sub(r"\s*\((journal ref from memory|source re)[^)]*\)?", "", s).strip()
        if k == "Gontcharov+2023b" and "unverified" not in s:   # F1 (CRITIC optional): arXiv:2402.06524 has no journal ref
            s += " (journal volume unverified)"
        out[k] = s
    return dict(sorted(out.items(), key=lambda kv: kv[0].lower()))


def refs(rows):
    bib = bibliography(rows)
    by = {}
    for r in rows:
        if r["group"] in ("lit", "ours_paper", "ying"):
            by.setdefault(r["short_ref"], set()).add(r["cluster"])
    lines = [(k, v, ", ".join(sorted(by.get(k, [])))) for k, v in bib.items()]
    h = 0.255 * (len(lines) + 4)
    fig = plt.figure(figsize=(W_IN, h))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    ax.set_ylim(0, len(lines) + 4)
    ax.set_xlim(0, 1)
    top = len(lines) + 4
    ax.text(0.006, top - 0.9, "References for lit_ages_table_*.png (age sources)", fontsize=14, weight="bold", color=INK, va="center")
    ax.text(0.006, top - 2.0, "Key", fontsize=10.5, weight="bold", color=INK, va="center")
    ax.text(0.15, top - 2.0, "Reference", fontsize=10.5, weight="bold", color=INK, va="center")
    ax.text(0.665, top - 2.0, "Clusters", fontsize=10.5, weight="bold", color=INK, va="center")
    ax.plot([0.003, 0.997], [top - 2.5] * 2, color=INK, lw=1)
    for i, (k, v, c) in enumerate(lines):
        y = top - 3 - i
        if i % 2:
            ax.add_patch(plt.Rectangle((0.003, y - 0.5), 0.994, 1.0, color=BAND, zorder=0, lw=0))
        ax.text(0.006, y, k, fontsize=9.5, color=INK, va="center")
        ax.text(0.15, y, v if len(v) <= 96 else v[:94] + "…", fontsize=9.5, color=INK, va="center")
        ax.text(0.665, y, c, fontsize=9.5, color=MUTED, va="center")
    ax.plot([0.003, 0.997], [top - 2.5 - len(lines)] * 2, color=INK, lw=1)
    out = os.path.join(HERE, "lit_ages_refs.png")
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)
    print(out, len(lines), "references")
    return out


if __name__ == "__main__":
    main()
