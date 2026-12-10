"""A6: where are the points missing in truncated W blocks? Largest EEP gaps (EEP, mass, logL, logTeff at both ends)."""
import sys, numpy as np
sys.argv += []
from trunc_weight import w_block, G
cases = [("m15w1000",10458,14.6),("m15w1000",11215,15.3),("47tuc",10142,13.4),("ngc4147w1000",10937,15.9),
         ("ngc6362w1000",11462,16.4),("m55w1000",20297,15.9),("m30w1000",20354,15.4),("ngc5466w1000",11432,15.3)]
for key, run, age in cases:
    d = w_block(f"{G}/iso_{key}/{run}/isos/isochrones_example.txt", age)
    d = d[np.argsort(d[:,0])]
    ge = np.diff(d[:,0]); top = np.argsort(ge)[::-1][:3]
    # turnoff = max logTeff
    ito = np.argmax(d[:,3])
    s = ", ".join(f"EEP {d[i,0]:.0f}->{d[i+1,0]:.0f} (m {d[i,1]:.4f}->{d[i+1,1]:.4f}, logL {d[i,2]:.2f}->{d[i+1,2]:.2f}, logTe {d[i,3]:.3f}->{d[i+1,3]:.3f})" for i in sorted(top))
    print(f"{key} {run} {age}: n {len(d)}, TO EEP {d[ito,0]:.0f} logL {d[ito,2]:.2f}; largest gaps: {s}")
