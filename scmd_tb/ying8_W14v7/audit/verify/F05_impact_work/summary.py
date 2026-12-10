import json, numpy as np
d = json.load(open("matched_distance.json"))
rows = []
print(f"{'fit':17s} {'dmu0(fit-Ying)':>14s} {'dage(fit-Ying)':>14s} | age@box  age@BV21  age@Ying_mu0(runs)  age@Ying_cell(runs)  Ying")
for k, v in d.items():
    b = v["box"]; dm = b["mu0"] - v["mu0_YingT7"]; da = b["age"] - v["Ying_age"]
    f = lambda x: "  none " if x is None else f"{x['age']:5.2f}({x['runs']})"
    print(f"{k:17s} {dm:+14.3f} {da:+14.2f} | {b['age']:6.2f}  {f(v['BV21'])}  {f(v['YingT7_mu0'])}  {f(v['YingT7_cell'])}  {v['Ying_age']}")
    if "yingiso" not in k and "DSEP4" not in k: rows.append((dm, da))
x, y = np.array(rows).T
p = np.polyfit(x, y, 1); r = np.corrcoef(x, y)[0, 1]
print(f"W fits (8 clusters): dage = {p[0]:.1f} * dmu0 + {p[1]:+.2f}  (r = {r:.2f}); residual sd {np.std(y - np.polyval(p, x)):.2f} Gyr")
