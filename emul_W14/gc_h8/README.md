# emul_W14/gc_h8: H v1.4 isochrones for M30 (started 2026-12-19)

The user asked for these in three messages:
- "let's also test out https://github.com/georgedufresne/CONF1DENCE-H ... make isochrone for M30 ... see how this one works";
- "do the M30 remake with emulator H as the priority ... it's a flow matching model so you have to do draws per point";
- "you can't do the central density method like the other emulator, at least 16 to 32 draws per point".

**Package.** CONF1DENCE-H commit 0e083d6 (`../CONF1DENCE-H_0e083d6`): H v1.4, the DSEE v2 flow-matching emulator.
- Weights: `H_v14.pt`, 128 ODE midpoint steps, calibrated draws.
- The model card says it is about 7 % more accurate than W ext in the central prediction on the held-out test shards
  (0.681 vs 0.733).
- It uses the same inputs and format as W, and the same `age_head_v8.pt` (md5 99520a5b, identical file).

## Generator: `gen_gc_iso_h.py`

One change against `../gc_v8` (W ext + v8): the model that places each point.
- **Backbone.** The (EEP, mass) backbone is `gc_v8`'s `invert()`, with the jump guard and the bottom-plateau drop, and
  the age head runs on the CPU. The masses are therefore the W ext + v8 masses.
- **Position.** Each point is H's per-output median of N_DRAWS = 32 random draws (each one an ODE integration from a
  Gaussian x0), not the central prediction. Seeds are run * 1000 + age index. H runs on the GPU.
- **Z.** z-factor 1.0, Ying's Z (the user's choice for his sets).
- **Cost.** One CPU core takes 72 s per age for the central prediction alone, 1.8 CPU-h per set. 32 draws make it
  ~58 CPU-h per set, so the generation runs on GPUs (`gen_h.batch`: gpuq or gpu_preempt, 1 GPU + 4 CPUs, requeue-safe).
- **Timing test.** `test/time_h.py` (job lh_hx_time): 3 ages of set 20814, and median-of-32 vs central.

## Order: H first in the CPU planner (lh_hx*, lm30h8*, lm30w8s)

1. **Generation.** The 60 fine-mass DSEP4 sets come first (`sets60.runs`), then the other 940 M30 sets (`runs_h_m30.txt`).
2. **60-set test** (`lit_fits/compare/emu_h8`). Both fits run on Ying's box with the M30_WVC setup:
   - M30_H8S: H on the 60 sets;
   - M30_W8S: W ext + v8 at the same Z, same sets and backbone (from `../gc_v8/iso_m30w1000`).
   They are compared with the real DSEP4 tracks (M30_D4F, Ying's Z), Ying's isochrones and the earlier W ext test
   (M30_W8E, our Z) by `compare_h8.py`.
3. **Full remake.** M30_H8 uses all M30 sets, the literature grid and MIST colours, as M30_W8 does.

## Submission (2026-12-19 15:22; user: "just submit to make the isochrones on whatever gives us the time as fast as possible")

**Driver.** `lit_fits/driver/run_h8.sh`, pid in `driver/h8.pid`.

**Jobs.** `gen_h.batch` runs one set per task on any GPU type, in every partition open to all accounts: gpuq,
gpu_preempt, a5000, a5500, a5000_w and a5500_w. Each task asks for 2 CPUs and 24 GB for 3 h, with requeue on
preemption. If a GPU runs out of memory, the batch is halved.
- lh_hx_gen60 (60 tasks) holds the fine-mass DSEP4 sets and was submitted first.
- lh_hx_gen (940 tasks) holds the rest.

**Benchmarks and timing.** The per-GPU benchmarks (`test/bench_h.py`) and the timing job were cancelled at the user's
request before they ran.
- The GPU queues are first-come-first-served (priority 1 for all) and almost fully allocated.
- The idle A5500s on centurion05 are reserved.

**Supported cards.** torch 2.8 cu128 is compiled for sm_70-sm_120, so every GPU type on the cluster runs it.

## 2026-12-21: NaN rows repaired; full refit restarted

- **The failure.** The full-set check failed: check_v8 saw an object dtype. Nine of the 1000 M30 sets each had one row
  where all six H outputs were NaN. np.median over the 32 draws is NaN when a single draw diverges.
- **How rare.** In 1024 fresh CPU draws at one of these points, none diverged. These are rare GPU-run events: 9 points
  in about 1.9e8.
- **The repair.** `fix_nan_rows.py` recomputed those 9 rows from 32 fresh draws each (all finite) and took their
  median. Each file changed in that one line only (`fix_nan_rows.log`). Backups are in the session scratchpad.
- **The generator.** `gen_gc_iso_h.py` now redraws any point whose median is non-finite and takes the NaN-free median.
- **The refit.** `lit_fits/driver/run_h8b.sh` runs the full check and then the refit M30_H8 (top tier).
