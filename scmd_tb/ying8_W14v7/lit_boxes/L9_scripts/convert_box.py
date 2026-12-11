import numpy as np
# joint solution (joint_mu_E.py, 'all'): mu0, E_nom with formal cov; inflated per report
mu0,E=13.086,0.147
s_mu,s_E,rho=0.07,0.020,-0.42
C=np.array([[s_mu**2,rho*s_mu*s_E],[rho*s_mu*s_E,s_E**2]])
for law,EbprpE,AG in [("CCM/O94/CV18/F19",1.30,2.65),("F99",1.355,2.54)]:
    k=EbprpE/1.339             # E_code per E_nom
    J=np.array([[1,AG],[0,k]]) # (DM_G, E_code) = J @ (mu0, E_nom)
    x=J@np.array([mu0,E]); Cx=J@C@J.T
    sd=np.sqrt(np.diag(Cx)); r=Cx[0,1]/sd[0]/sd[1]
    mu0_code=x[0]-2.740*x[1]
    print(f"{law:18s} DM_G {x[0]:.3f} +- {sd[0]:.3f}  E_code {x[1]:.3f} +- {sd[1]:.3f}  rho {r:+.2f}  code-implied mu0 {mu0_code:.3f}")
# literature points in pipeline units
print("mock  DM 13.280 E 0.200 -> code mu0", round(13.28-2.74*0.20,3))
print("paper real-data DM 13.333 E 0.183 -> code mu0", round(13.333-2.74*0.183,3))
print("real-data best cells pile DM<=13.24, E 0.20 -> code mu0", round(13.24-2.74*0.20,3))
# BC bug prediction (audit F34: fehm300 - fehp025 at TO dBP-RP -0.050, dG +0.150; SGB dG +0.050, dBP-RP -0.058)
for lab,dG,dC in [("TO",0.150,-0.050),("SGB",0.050,-0.058),("MS MG5",0.125,-0.051)]:
    print(f"fehm300 compensation ({lab}): DM {13.476-dG:.3f}, E {0.143-dC/1.339:.3f}")
# EB-only route for DM_G
for AVmAG in (0.46,0.51): print("EB route DM_G = 13.51 -",AVmAG,"x 0.147 =",round(13.51-AVmAG*0.147,3))
