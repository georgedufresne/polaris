import numpy as np
mu=lambda p: 5*np.log10(1000/p)-5
for lab,p in [("HR23 dist50 4189.4 pc ->plx",1000/4189.43),("Brogaard21 L21",0.237),("HR23 raw mean",0.21538),("CG20 DR2 raw",0.192),("CG20 DR2 +0.029 (L18 QSO)",0.221),("Dias21 DR2 raw",0.189)]:
    print(f"{lab:32s} plx {p:.4f} mu0 {mu(p):.3f}")
for lab,p in [("HR23 L21 -0.007 (VB21)",1000/4189.43-0.007),("Brogaard21 L21 -0.007",0.237-0.007),("HR23 L21 -0.015 (Stassun)",1000/4189.43-0.015),("HR23 raw +0.017 global",0.21538+0.017)]:
    print(f"{lab:32s} plx {p:.4f} mu0 {mu(p):.3f}")
p=1000/4189.43
for s in (0.006,0.010,0.015): print("sys",s,"mas -> +-%.3f mag"%(5/np.log(10)*s/p))
print("HR23 16/84:",mu(1000/4170.30),mu(1000/4208.74))
