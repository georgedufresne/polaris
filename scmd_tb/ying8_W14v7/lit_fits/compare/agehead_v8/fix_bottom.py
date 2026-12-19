#!/usr/bin/env python3
"""Bottom-of-MS mass plateau in the age-head v8 W isochrones (2026-12-19).

isochrone_W.age_inversion makes the mass monotonic by a running minimum from the tip (tol > 0). With age head v8, at
old ages the root mass near the bottom of the main sequence (EEP ~230-235, ~0.35 Msun, F606W ~9 mag below the fit
window) rises again towards lower EEP, so the leading 50-160 rows of an age block are clamped to ONE mass while their
L and Teff keep changing. The production v7 files never have this (their lowest two masses always differ).

The sCMD code (ast.make_scmd_ast) interpolates F606W/F814W in mass with interp1d(fill_value="extrapolate"). Binary
companions (0.5-1 x the primary mass) lighter than the lowest isochrone mass are extrapolated through the first
interval; when that interval has zero width the result is inf/nan and the AST lookup crashes ("'x' must be finite").

Fix, isochrone side only (the pipeline is untouched): in every age block, of the leading run of rows with the block's
lowest mass keep only the LAST one (the row where the mass starts rising again). Every other row and every block
without a plateau is copied byte for byte. These rows are only ever reached by companions below ~0.36 Msun, which add
~1e-4 of the primary's flux in the fit window.

    fix_bottom.py ISO_IN ISO_OUT          one file; prints "ages fixed, rows dropped"
"""
import sys


def fix(src, dst):
    lines = open(src).read().splitlines(keepends=True)
    out, n_age, n_drop, i = [], 0, 0, 0
    while i < len(lines):
        s = lines[i]
        if s.startswith("#") or not s.strip():
            out.append(s); i += 1; continue
        age = s.split()[1]
        j = i
        while j < len(lines) and not lines[j].startswith("#") and lines[j].strip() and lines[j].split()[1] == age:
            j += 1
        block = lines[i:j]
        m = [float(r.split()[2]) for r in block]
        k = 0
        while k + 1 < len(m) and m[k + 1] == m[0]:
            k += 1                      # rows 0..k share the lowest mass; keep row k
        if k:
            n_age += 1; n_drop += k
        out.extend(block[k:])
        i = j
    with open(dst + ".tmp", "w") as f:
        f.writelines(out)
    import os
    os.replace(dst + ".tmp", dst)
    return n_age, n_drop


if __name__ == "__main__":
    a, d = fix(sys.argv[1], sys.argv[2])
    print(f"{sys.argv[1]}: {a} ages fixed, {d} rows dropped")
