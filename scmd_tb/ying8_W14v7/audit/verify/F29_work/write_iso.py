"""Write Ying's Zenodo M55 isochrones for one run in MakeTestCMD's block format (see m15_martin_replica/write_martin_isochrones.py)."""
import h5py, sys
run = sys.argv[1]; out = sys.argv[2]
f = h5py.File('/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/zenodo/M55/M55_MC_iso.h5', 'r')
var = dict(zip([x.decode() for x in f[f'{run}/var/axis0'][:]], f[f'{run}/var/block0_values'][0]))
ml, ac = var['CMIXLA'], var['ALPHAC']
g = f[f'{run}/isochrones/cmd']
txt = []
for age in sorted(g.keys(), key=int):
    cols = [x.decode() for x in g[age]['axis0'][:]]
    assert cols == ['EEP', 'Mass', 'F606W', 'F814W'], cols
    v = g[age]['block0_values'][:]
    n = len(v)
    hdr = f"#{n:3d}{ml:9.6f}{ac:8.4f}{float(age):6.0f}."
    assert len(hdr) == 28
    rows = [f"{int(r[0]):4d} {r[1]:.6f} {r[2]:.4f} {r[3]:.4f}" for r in v]
    txt += [f"#NPTS {n}", hdr, "# EEP Mass F606W F606W-F814W", *rows, "", ""]
open(out, 'w').write("\n".join(txt) + "\n")
print(run, var['FeH'], ml, ac, var['cocoef'], len(g.keys()), 'blocks')
