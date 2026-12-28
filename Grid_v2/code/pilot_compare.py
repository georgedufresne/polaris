#!/usr/bin/env python3
"""Grid_v2 pilot: standard namelist (std) vs the careful namelist with the c370 start (careful_c370), on the same rows.
Reads status/<block>/<row>.txt for rows 0-511 (the pilot ran the ladder and, where the ladder did not reach careful_c370,
a probe run of it, whose track is in tests/probe/careful_c370/). Writes logs/pilot_compare.txt.
  - completion of each (tip / endage / early / none) and of the ladder as a whole, by mass;
  - CPU seconds of each on rows where both completed;
  - track agreement on rows where both completed: end age and log L at the end (tip tracks), log L / log Teff at 5 and
    12 Gyr where both tracks reach it.
"""
import glob
import gzip
import json
import numpy as np

G = "/dartfs-hpc/scratch/f007058/Grid_v2"
cols = json.load(open(f"{G}/env/columns.json"))
D = np.load(f"{G}/env/design.npy", mmap_mode="r")
im, iz, ife = cols.index("mass"), cols.index("Z"), cols.index("FeH")
out = []
say = lambda s="": (out.append(s), print(s))


def parse(f):
    s = open(f).read().split()
    d = {"row": int(s[0])}
    for kv in s[1:]:
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = v
    att = {}
    for a in d.get("attempts", "").split(","):
        p = a.split(":")
        if len(p) >= 4:
            att[p[0]] = (p[1], float(p[2]), int(p[3]))
    pr = d.get("probe", "").split(":")
    if len(pr) >= 4:
        att[pr[0]] = (pr[1], float(pr[2]), int(pr[3]))
    d["att"] = att
    return d


def track(path):
    try:
        rows = [l.split() for l in gzip.open(path, "rt") if len(l.split()) > 20]
        a = np.array([[float(r[0]), float(r[5])] for r in rows if "E" in r[0].upper()])   # data lines only (header rows are column numbers/names)
        return a
    except Exception:
        return None


S = [parse(f) for f in glob.glob(f"{G}/status/*/*.txt")]
S = [s for s in S if s["row"] <= 511]
say(f"pilot rows with status: {len(S)} of 512")
ends = {}
for s in S:
    ends[s.get("end")] = ends.get(s.get("end"), 0) + 1
say(f"ladder result: {ends}")
ok = lambda e: e in ("tip", "endage")
both, rows_std_only, rows_c_only, neither = [], [], [], []
for s in S:
    a = s["att"]
    if "std" not in a or "careful_c370" not in a:
        continue
    st, ca = ok(a["std"][0]), ok(a["careful_c370"][0])
    (both if st and ca else rows_std_only if st else rows_c_only if ca else neither).append(s)
n = len(both) + len(rows_std_only) + len(rows_c_only) + len(neither)
say(f"rows with both std and careful_c370 run: {n}")
say(f"  both complete {len(both)}, std only {len(rows_std_only)}, careful only {len(rows_c_only)}, neither {len(neither)}")
say(f"  std completes {(len(both) + len(rows_std_only)) / max(n, 1):.1%}; careful_c370 completes {(len(both) + len(rows_c_only)) / max(n, 1):.1%}")
say("by mass: n, std complete, careful complete, ladder complete")
edges = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.3]
for lo, hi in zip(edges[:-1], edges[1:]):
    k = [s for s in S if lo <= D[s["row"], im] < hi and s.get("end") != "skipped_z"]
    if not k:
        continue
    st = np.mean([ok(s["att"].get("std", ("x",))[0]) for s in k])
    ca = np.mean([ok(s["att"].get("careful_c370", ("x",))[0]) for s in k])
    la = np.mean([ok(s.get("end")) for s in k])
    say(f"  {lo:.1f}-{hi:.1f} Msun: {len(k):4d}  std {st:6.1%}  careful {ca:6.1%}  ladder {la:6.1%}")
if both:
    ts = np.array([s["att"]["std"][2] for s in both]); tc = np.array([s["att"]["careful_c370"][2] for s in both])
    say(f"CPU on rows where both complete: std median {np.median(ts) / 60:.1f} min (mean {ts.mean() / 60:.1f}); careful median "
        f"{np.median(tc) / 60:.1f} min (mean {tc.mean() / 60:.1f}); ratio of totals {tc.sum() / ts.sum():.2f}")
    # track agreement (std track is the kept one in tracks/ when std completed; careful one in tests/probe/)
    dage, dl, d5, d12 = [], [], [], []
    for s in both:
        r = s["row"]; b = f"{r // 1024:03d}"; mc = 8388608 + r
        A = track(f"{G}/tracks/{b}/m{mc}.gz"); B = track(f"{G}/tests/probe/careful_c370/{b}/m{mc}.gz")
        if A is None or B is None or len(A) < 5 or len(B) < 5:
            continue
        if s["att"]["std"][0] == "tip" and s["att"]["careful_c370"][0] == "tip":
            dage.append(B[-1, 0] / A[-1, 0] - 1); dl.append(B[-1, 1] - A[-1, 1])
        for t, L in ((5e9, d5), (12e9, d12)):
            if A[-1, 0] > t and B[-1, 0] > t and A[0, 0] < t:
                L.append(np.interp(t, B[:, 0], B[:, 1]) - np.interp(t, A[:, 0], A[:, 1]))
    q = lambda x: f"median {np.median(x):+.4f}, 95% |x| {np.percentile(np.abs(x), 95):.4f}, max |x| {np.abs(x).max():.4f} (n {len(x)})" if x else "n 0"
    say(f"careful - std, tip age (fractional): {q(dage)}")
    say(f"careful - std, log L at the tip: {q(dl)}")
    say(f"careful - std, log L at 5 Gyr: {q(d5)}")
    say(f"careful - std, log L at 12 Gyr: {q(d12)}")
bad = [s for s in S if s.get("end") in ("early", "none")]
say(f"rows the whole ladder could not complete: {len(bad)}")
for s in bad[:30]:
    r = s["row"]
    say(f"  row {r}: M {D[r, im]:.3f} [Fe/H] {D[r, ife]:+.2f} Z {D[r, iz]:.4f} end {s.get('end')} age {s.get('age_gyr')} attempts {s.get('attempts')}")
open(f"{G}/logs/pilot_compare.txt", "w").write("\n".join(out) + "\n")
