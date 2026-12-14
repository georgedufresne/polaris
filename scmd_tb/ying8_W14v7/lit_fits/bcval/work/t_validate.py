import sys; sys.path.insert(0, "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/work")
import numpy as np
from bclib import Mist, VC, Phx, Marcs, sirianni_synth
B = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/inputs/bc"
# 1. VC vs production V&C table for M30 (feh -2.31, afe 0.4 -> FEHA -2.11)
z = np.load(f"{B}/bc_vcs_acs_wfc_M30.npz"); p, bc = z["points"], z["bc"]
vc = VC(-2.11)
k = (p[:, 0] > 4500) & (p[:, 0] < 7000) & (p[:, 1] >= 1.5) & (p[:, 1] <= 4.6)
c_prod = bc[k, 1] - bc[k, 0]          # BC = -mag: colour = F606W-F814W = -bc606 + bc814
c_me = vc(p[k, 0], p[k, 1])
print("VC vs production M30 table: N", k.sum(), "max|diff|", np.nanmax(np.abs(c_me - c_prod)))
# sirianni closed form vs my vcvi
print("Sirianni closed form vs vcvi: max|diff|", np.nanmax(np.abs(sirianni_synth(vc(p[k,0],p[k,1],'vi')) - c_me)))
# 2. MIST vs production npz fehm225
z = np.load(f"{B}/bc_mist_acs_wfc_fehm225.npz"); p, bc = z["points"], z["bc"]
k = (p[:, 0] > 4500) & (p[:, 0] < 7000) & (p[:, 1] >= 1.5) & (p[:, 1] <= 4.6)
m = Mist()
print("MIST vs production fehm225 npz: max|diff|", np.nanmax(np.abs(m(p[k,0], p[k,1], -2.25) - (bc[k,1]-bc[k,0]))))
# 3. sanity: solar-ish points
for name, f in (("MIST", lambda t,g,w: m(t,g,0.0,w)), ("PHX", lambda t,g,w: Phx()(t,g,0.0,0.0,w)), ("MARCS", lambda t,g,w: Marcs('p00')(t,g,0.0,w))):
    print(name, "Sun (5772, 4.44, [Fe/H] 0): V-I %.3f  F606W-F814W %.3f  V-Ks %.3f" % (f(5772,4.44,'vi')[0], f(5772,4.44,'acs')[0], f(5772,4.44,'vk')[0]))
print("VC Sun V-I %.3f ACS %.3f" % (VC(0.0)(5772,4.44,'vi')[0], VC(0.0)(5772,4.44)[0]) if False else "")
