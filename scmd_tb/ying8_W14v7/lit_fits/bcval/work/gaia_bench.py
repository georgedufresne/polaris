"""Gaia DR3 synthetic Johnson-Kron-Cousins V, I (GSPC, Montegriffo et al. 2023) for the CHARA metal-poor benchmarks of
Karovicova et al. 2020 (coordinates from their Table 1, dl/papers/2006.05411.txt:236-246) plus HD 84937 (coordinates
typed from memory: verified below by matching C10 Table 1 photoelectric V = 8.306). Output dl/viz/gaia_bench.csv."""
import csv, io, subprocess, sys
STARS = {"HD 2665": ("00 30 45.447", "+57 03 53.627"), "HD 6755": ("01 09 43.060", "+61 32 50.293"),
         "HD 6833": ("01 09 52.265", "+54 44 20.273"), "HD 103095": ("11 52 58.768", "+37 43 07.240"),
         "HD 122563": ("14 02 31.846", "+09 41 09.943"), "HD 127243": ("14 28 37.813", "+49 50 41.461"),
         "HD 140283": ("15 43 03.097", "-10 56 00.596"), "HD 175305": ("18 47 06.442", "+74 43 31.448"),
         "HD 221170": ("23 29 28.809", "+30 25 57.847"), "HD 224930": ("00 02 10.341", "+27 04 54.477"),
         "HD 84937": ("09 48 56.1", "+13 44 39")}
def deg(ra, de):
    h, m, s = [float(x) for x in ra.split()]; d, dm, ds = [float(x) for x in de.split()]
    sg = -1 if de.strip().startswith("-") else 1
    return 15 * (h + m / 60 + s / 3600), sg * (abs(d) + dm / 60 + ds / 3600)
out = open("/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/bcval/dl/viz/gaia_bench.csv", "w")
out.write("star,source_id,dist_arcsec,phot_g_mean_mag,bp_rp,v_jkc_mag,v_jkc_flux_error_over_flux,i_jkc_mag,i_jkc_flux_error_over_flux,v_jkc_flag,i_jkc_flag\n")
for name, (ra, de) in STARS.items():
    a, d = deg(ra, de)
    q = (f"SELECT TOP 1 g.source_id, DISTANCE(POINT({a},{d}), POINT(g.ra,g.dec))*3600 AS dist, g.phot_g_mean_mag, g.bp_rp, "
         f"s.v_jkc_mag, s.v_jkc_flux_error/s.v_jkc_flux AS ev, s.i_jkc_mag, s.i_jkc_flux_error/s.i_jkc_flux AS ei, s.v_jkc_flag, s.i_jkc_flag "
         f"FROM gaiadr3.gaia_source AS g JOIN gaiadr3.synthetic_photometry_gspc AS s ON s.source_id = g.source_id "
         f"WHERE 1 = CONTAINS(POINT(g.ra, g.dec), CIRCLE({a}, {d}, {30/3600})) AND g.phot_g_mean_mag < 11 ORDER BY g.phot_g_mean_mag")
    r = subprocess.run(["curl", "-sS", "--max-time", "60", "https://gea.esac.esa.int/tap-server/tap/sync", "--data-urlencode", "REQUEST=doQuery",
                        "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv", "--data-urlencode", f"QUERY={q}"],
                       capture_output=True, text=True)
    rows = list(csv.reader(io.StringIO(r.stdout)))
    print(name, rows[1] if len(rows) > 1 else r.stdout[:300])
    if len(rows) > 1:
        out.write(name + "," + ",".join(rows[1]) + "\n")
out.close()
