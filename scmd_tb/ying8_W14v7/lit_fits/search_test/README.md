# search_test: is the (mu, E) search too free? (2026-12-11)

`search_breadth_test.py` recomputes each production strict posterior (frozen posterior.weigh, same null, cut, runs, age
limits and box) from three sets of scored cells: `og` = the original grid search (stage-3 rows only, 12 cells per
(run, age) on the 0.01 E nodes), `coarseE` = refined rows on the 0.01 E nodes only, `prod` = the refined rows
(KS descent, E steps 0.001) = production. Results: `search_breadth_results.txt` (per-fit `out_*.txt`).

Result: the refinement never pushes ages older. M30 16.39 -> 16.36, M55 15.77 -> 15.47, NGC 6362 12.61 -> 12.47, 47 Tuc,
M15 W and NGC 4147 with Ying's isochrones move <= 0.1 Gyr; NGC 4147 W 14.47 -> 13.89, NGC 5053 14.52 -> 13.27, NGC 5466
12.49 -> 11.36 move YOUNGER (the original search misses the KS minima, best z higher); M15 DSEP4 has no passing cell at
all with the original search (best z +4.0 vs +2.5 refined). The implied mu0 moves <= 0.1 mag. So the old ages of
M30/M55/M15-W do not come from the search breadth; the refinement admits 3-5x more marginal (run, age) units, which is
where the cut k matters (lit_fits/STATS.md sect. 3.5).
