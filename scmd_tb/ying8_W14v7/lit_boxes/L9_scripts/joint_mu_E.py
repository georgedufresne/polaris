"""Joint least-squares for (mu0, E_nom) from isochrone-independent constraints (NGC 6791).
E_nom = law-nominal (early-type) E(B-V); A_V(TO star) = 3.11 E_nom (L0: A_G 2.65 + (A_V-A_G) 0.46)."""
import numpy as np
AV=3.11
rows=[ # (a_mu, a_E, value, sigma, label): a_mu*mu0 + a_E*E = value
 (1, AV, 13.51, 0.06, "EB (m-M)_V Brogaard 2011/2012"),
 (1, 0,  13.14, 0.10, "Gaia DR3/EDR3 L21 (HR23 13.111; -0.007 VB21 13.175)"),
 (1, 1.9,13.11+1.9*0.155, 0.10, "Asteroseismic (Basu11/Wu14/Kallinger18; dmu0/dE=-1.9 Basu Table dep)"),
 (0, 1,  0.137, 0.015, "SFD x 0.88 (SF11 normalisation) / Bayestar19 0.124-0.150"),
 (0, 1,  0.160/0.91, 0.030, "Brogaard11 spectroscopic Teff (TO own -> nominal /0.91)"),
 (0, 1,  0.155, 0.016, "ATTM07 Stromgren"),
 (0, 1,  0.153, 0.050, "Brogaard11 NaD"),
]
def solve(rs):
    A=np.array([[r[0],r[1]] for r in rs],float); y=np.array([r[2] for r in rs]); s=np.array([r[3] for r in rs])
    W=np.diag(1/s**2); C=np.linalg.inv(A.T@W@A); x=C@A.T@W@y
    res=(y-A@x)/s; chi2=(res**2).sum(); dof=len(rs)-2
    return x,C,res,chi2,dof
for lab,sel in [("all",rows),("no seismic",[r for r in rows if not r[4].startswith("Aster")]),
                ("no Brogaard-spec E",[r for r in rows if not r[4].startswith("Brogaard11 spec")]),
                ("Gaia+EB only + SFD",[rows[0],rows[1],rows[3]]),("Gaia+EB only",[rows[0],rows[1]]+[]) ]:
    if len(sel)<2: continue
    try: x,C,res,chi2,dof=solve(sel)
    except np.linalg.LinAlgError: continue
    f=max(1,np.sqrt(chi2/dof)) if dof>0 else 1
    print(f"{lab:22s} mu0 {x[0]:.3f} +- {np.sqrt(C[0,0]):.3f} (x{f:.2f}: {f*np.sqrt(C[0,0]):.3f})  E_nom {x[1]:.3f} +- {np.sqrt(C[1,1]):.3f} ({f*np.sqrt(C[1,1]):.3f})  rho {C[0,1]/np.sqrt(C[0,0]*C[1,1]):+.2f} chi2 {chi2:.2f}/{dof}")
    if lab=="all":
        for r,z in zip(sel,res): print(f"   {r[4]:70s} pull {z:+.2f}")
        mu0,E=x
        for law,k_code in [("CCM/O94/CV18/F19 (E(BP-RP)/E 1.30)",1.30/1.339),("F99 (1.355)",1.355/1.339)]:
            Ec=E*k_code
            print(f"   code E = {Ec:.3f} [{law}];  DM_G(code) = mu0 + 2.740 Ec = {mu0+2.740*Ec:.3f}")
        print("   DM_G via EB: 13.51 - (A_V-A_G)E = 13.51 - 0.46*E =", round(13.51-0.46*E,3), "(F99 0.51:", round(13.51-0.51*E,3),")")
