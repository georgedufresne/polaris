"""CRITIC: as recompute_boxes.py but with reddening-dependent family distances moved to the adopted E(B-V) (approximate; see CRITIC.md W11).
(typed in again from BOXES.md, not imported from make_boxes.py), and comparison with boxes.csv."""
import csv, math
R, K68 = 2.68, 1.06
F = {  # cluster: (families [(mu, sd)], Lengen (mu, stat) from VizieR, E(B-V), sd_lit, dr68, sys)
 "M15": ([(15.196,.047),(15.18,.057),(15.08,.09),(15.15,.24),(15.18,.08),(15.08,.08),(15.08,.10)], (14.8746,.0226), .095,.010,.005,.05),
 "47Tuc": ([(13.27,.045),(13.27,.035),(13.26,.06),(13.30,.10),(13.254,.08)], (13.1916,.0647), .028,.007,.005,.04),
 "M30": ([(14.45,.19),(14.69,.12),(14.654,.08),(14.79,.12),(14.75,.10),(14.555,.11),(14.51,.11),(14.65,.13)], (14.3722,.0326), .045,.010,.003,.05),
 "M55": ([(13.45,.11),(13.58,.10),(13.586,.086),(13.614,.08),(13.54,.08),(13.544,.108)], (13.4272,.0328), .113,.012,.002,.05),
 "NGC4147": ([(16.40,.073),(16.37,.116),(16.29,.08),(16.34,.12),(16.13,.12)], (16.1847,.0328), .021,.005,.005,.05),
 "NGC5053": ([(16.12,.07),(16.31,.08),(16.19,.12)], (15.9405,.0285), .015,.004,.002,.05),
 "NGC5466": ([(15.977,.07),(16.07,.08),(15.98,.12),(16.11,.39)], (15.7655,.0265), .015,.005,.002,.05),
 "NGC6362": ([(14.529,.064),(14.418,.17),(14.44,.10),(14.49,.05),(14.486,.108),(14.512,.15),(14.44,.075)], (14.3166,.0227), .068,.010,.002,.05),
}
def wm(v):
    w=[1/s**2 for _,s in v]; m=sum(wi*x for wi,(x,_) in zip(w,v))/sum(w)
    return m, 1/math.sqrt(sum(w)), sum(wi*(x-m)**2 for wi,(x,_) in zip(w,v)), max(len(v)-1,1)
ref = {r["cluster"]: r for r in csv.DictReader(open("boxes.csv"))}
print("cluster  mu0 sd | E68 sd | mu606c | box mu0 | box E | rect3 mu606 | csv: mu0 sd E68 sd mu606 rect3")
for c,(fam,L,e,se,dr,sys) in F.items():
    mn,sn,cn,nn = wm(fam); ma,_,_,_ = wm(fam+[(L[0], math.hypot(L[1],.04))])
    mu0=(ma+mn)/2; half=abs(ma-mn)/2; sf=sn*math.sqrt(max(1,cn/nn))
    sE=max(se,.01,.1*e); E68=K68*e; sE68=math.sqrt((K68*sE)**2+(.04*e)**2+dr**2)
    smu=max(.03, math.sqrt(sf**2+sys**2+half**2+(.10*E68)**2+.02**2))
    lo,hi=max(0,E68-3*sE68),E68+3*sE68
    r=ref[c]
    print(f"{c:8s} {mu0:.3f} {smu:.3f} | {E68:.4f} {sE68:.4f} | {mu0+R*E68:.3f} | {mu0-3*smu:.3f}-{mu0+3*smu:.3f} | {lo:.4f}-{hi:.4f} | "
          f"{mu0-3*smu+R*lo:.3f}-{mu0+3*smu+R*hi:.3f} | csv {r['mu0']} {r['mu0_sd']} {r['E68']} {r['E68_sd']} {r['mu606_center']} "
          f"{r['grid3_mu606_lo']}-{r['grid3_mu606_hi']} box {r['box_mu0_lo']}-{r['box_mu0_hi']} {r['box_E68_lo']}-{r['box_E68_hi']}")
