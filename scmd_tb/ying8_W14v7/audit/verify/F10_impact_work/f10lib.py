import sys, os, io, ast, contextlib, importlib.util, numpy as np, pandas as pd
REAL = "/dartfs-hpc/scratch/f007058/scmd_ngc6791_real"
def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    return m
M = _load("scmdmod", f"{REAL}/noco/scmd_grid_red_dist_chaboyer_g_err_3err_test_emul.py")
K = _load("ksmod", f"{REAL}/noco/2d_ks_comparison_grid_chaboyer_kde_emul.py")
# binary quota sampler: verbatim function from the paper's binary test script, executed in the production module namespace
src = open(os.path.expanduser("~/scmd_grid_red_dist_chaboyer_g_err_3err_test_binaries_imf.py")).read()
tree = ast.parse(src)
fn = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "quota_sample_stars"][0]
exec(compile(ast.Module([fn], []), "binq", "exec"), M.__dict__)
quota_bin = M.__dict__["quota_sample_stars"]
GAIA = f"{REAL}/inputs/cleaned_ngc6791_no_blue_stragglers.csv"
COMP = f"{REAL}/inputs/g_mag_star_counts_and_completeness.csv"
with contextlib.redirect_stdout(io.StringIO()):
    RED, BLUE = M.load_regional_scatter_data(f"{REAL}/inputs/ngc6791_bin_statistics_red_region.csv", f"{REAL}/inputs/ngc6791_bin_statistics_blue_region.csv")
OBS = pd.read_csv(GAIA)
OBS = OBS[(OBS.BP_RP >= 0.9) & (OBS.BP_RP <= 1.7) & (OBS.Gmag >= 16.25) & (OBS.Gmag <= 18.0)]
CS = 1.7554049999999997 - 0.9020960000000002; MS = 18.999708 - 15.588097
_iso = {}
def iso(path, age, mu, E):
    k = (path, age, mu, E)
    if k not in _iso:
        with contextlib.redirect_stdout(io.StringIO()):
            _iso[k] = M.load_isochrone_with_bol_corr(path, age * 1e9, mu, E)
    return _iso[k]
def scmd(path, age, mu, E, fb, seed, clean=False):
    d = iso(path, age, mu, E)
    np.random.seed(seed)
    with contextlib.redirect_stdout(io.StringIO()):
        cat = quota_bin(d, GAIA, COMP, imf_slope=-1.02, binary_fraction=fb)
        G, BP, RP, C = M.add_regional_g_magnitude_scatter(cat["G"], cat["BP"], cat["RP"], d, RED, BLUE)
    if clean:  # paper's cleaning: drop stars > 0.05 (normalised) from the ridge; ridge = this cell's isochrone
        c_iso = (d["Gaia_BP_EDR3"] - d["Gaia_RP_EDR3"]).values; g_iso = d["Gaia_G_EDR3"].values
        m = (g_iso > 15.0) & (g_iso < 19.5)
        o = np.argsort(d["initial_mass"].values[m]); ci, gi = c_iso[m][o], g_iso[m][o]
        keep = np.r_[True, (np.diff(ci) ** 2 + np.diff(gi) ** 2) > 1e-10]
        with contextlib.redirect_stdout(io.StringIO()):
            dist = M.calculate_perp_distance_to_ridge_normalized(C, G, ci[keep], gi[keep], CS, MS)
        dist = np.abs(np.asarray(dist)); ok = dist <= 0.05
        G, C = G[ok], C[ok]
    s = pd.DataFrame({"G_obs": G, "BP_RP_obs": C})
    return s[(s.BP_RP_obs >= 0.9) & (s.BP_RP_obs <= 1.7) & (s.G_obs >= 16.25) & (s.G_obs <= 18.0)]
def ks(obs, sim):
    c = K.CMD_2DKS_Comparison.__new__(K.CMD_2DKS_Comparison)
    c.observed_data = obs; c.simulated_data = sim
    return c.calculate_2d_ks_statistic()[0]
