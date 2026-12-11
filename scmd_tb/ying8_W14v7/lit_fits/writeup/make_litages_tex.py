"""Write lit_ages_longtable.tex (globular clusters only) from ../../lit_boxes/lit_ages.csv for summary_v1.tex.
Ying 2025 Table 7 rows are bold with marker Y; our rows italic; literature rows cited in his Table 7 keep the dagger."""
import pandas as pd

SRC = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/lit_ages.csv"
OUT = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/writeup/lit_ages_longtable.tex"
REP = [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"), ("$", r"\$"),
       ("{", r"\{"), ("}", r"\}"), ("~", r"$\sim$"), ("^", r"\^{}"), ("<", r"$<$"), (">", r"$>$"),
       ("±", r"$\pm$"), ("×", r"$\times$"), ("Δ", r"$\Delta$"), ("χ", r"$\chi$"), ("²", r"$^2$"),
       ("–", "--"), ("†", r"\textdagger{}"), ("−", "-"), ("≈", r"$\approx$"), ("≤", r"$\le$"), ("≥", r"$\ge$"),
       ("α", r"$\alpha$"), ("σ", r"$\sigma$")]


def esc(x):
    if pd.isna(x):
        return ""
    s = str(x)
    for a, b in REP:
        s = s.replace(a, b)
    if any(ord(c) > 127 for c in s):
        raise ValueError(f"unhandled character in {s!r}")
    return s


d = pd.read_csv(SRC)
d = d[(d.cluster != "NGC 6791") & d.in_png.astype(bool)]
order = ["M15", "M30", "M55", "NGC 4147", "NGC 5053", "NGC 5466", "47 Tuc", "NGC 6362"]
rows = []
for cl in order:
    x = d[d.cluster == cl]
    x = pd.concat([x[x.group == "ying"], x[x.group == "ours"], x[x.group == "lit"]])
    first = True
    for _, r in x.iterrows():
        age, feh, meth, mark = esc(r.disp_age), esc(r.disp_feh), esc(r.disp_meth), esc(r.mark)
        if r.group == "ying":
            age, meth, tag = rf"\textbf{{{age}}}", rf"\textbf{{{meth}}}", r"\textbf{Y}"
        elif r.group == "ours":
            age, meth, tag = rf"\textit{{{age}}}", rf"\textit{{{meth}}}", "ours"
        else:
            tag = ""
        name = rf"\textbf{{{cl}}}" if first else ""
        if not first and r.group == "lit" and prev != "lit":
            rows.append(r"\cmidrule(l){2-6}")
        rows.append(f"{name} & {age} & {feh} & {meth} & {tag} & {mark} \\\\")
        first, prev = False, r.group
    rows.append(r"\midrule")
rows[-1] = r"\bottomrule"
head = r"""\begin{longtable}{@{}l p{2.9cm} p{2.1cm} p{6.9cm} l l@{}}
\caption{Literature ages of the eight globular clusters (from \texttt{lit\_boxes/lit\_ages.csv}, %d rows drawn in the
PNG tables). Bold rows marked \textbf{Y} are Ying et al.\ (2025) Table~7; italic rows are our production fits;
\textdagger\ = literature value cited in Ying's Table~7. Marks: a = NGC~5053 row from his fiducial-line file (F03);
b = 2D-KS row not reproducible from his files (F24, F25); d = set by his $E\ge0.08$ floor (F06); e = our
box-corner/age-ceiling fit (F01, F06); * = relative age; c = compilation; u = not read in the original.}
\label{tab:litages}\\
\toprule
Cluster & Age (Gyr) & [Fe/H] & Method (source) & & mark\\
\midrule
\endfirsthead
\toprule
Cluster & Age (Gyr) & [Fe/H] & Method (source) & & mark\\
\midrule
\endhead
\multicolumn{6}{r}{\footnotesize continued}\\
\endfoot
\endlastfoot
""" % len(d)
open(OUT, "w").write("{\\footnotesize\n" + head + "\n".join(rows) + "\n\\end{longtable}\n}\n")
print(OUT, len(d), "rows")
