#!/usr/bin/env python3
"""CPU plan for the campaign's Slurm arrays (2026-12-14; replaces the per-array rule of run_campaign.sh's throttle_daemon,
which deadlocked when two campaign arrays on one account were pending: each saw the other as "another job with pending
tasks" and held itself forever).
Rule, per account (caps: physics 240, free 32, counted over ALL of the user's jobs):
  budget = cap - CPUs running in the user's NON-campaign jobs on that account;
  if a non-campaign job of the user on that account has pending tasks, the campaign may not grow: budget = the CPUs the
  campaign arrays are running now (each array keeps what it runs);
  the budget is handed to the live campaign arrays in submission order (active.txt order): each gets
  min(ntasks, max(running tasks, remaining budget / cpus_per_task)) and the remaining budget shrinks accordingly.
GPU jobs (2026-12-19, user: "the cpu slots only count on physics allocation"): a job on a GPU partition (GPU_PARTS; a
pending job's partition list counts if any entry is one) is outside the CPU caps: it is not counted, and a campaign
array there is allowed all its tasks.
Prints "JOBID ALLOWED RUNNING ACCOUNT" per live campaign array (ALLOWED 0 = keep held).
    throttle_plan.py ACTIVE_FILE"""
import subprocess
import sys

CAP = {"physics": 240, "free": 32}
GPU_PARTS = {"gpuq", "gpu_preempt", "a5000", "a5500", "a5000_w", "a5500_w", "a100", "ood"}
active = []
for line in open(sys.argv[1]):
    p = line.split()
    if len(p) == 4:
        active.append((p[0], p[1], int(p[2]), int(p[3])))
camp = {j for j, *_ in active}
out = subprocess.run(["squeue", "-u", "f007058", "-h", "-o", "%F %a %t %C %j %P"], capture_output=True, text=True).stdout
run_cpu = {}                       # (jobid) -> running CPUs
run_tasks = {}                     # (jobid) -> running tasks
pend = set()                       # jobids with a pending record
names = {}                         # jobid -> job name
other_run = {a: 0 for a in CAP}
other_pend = {a: False for a in CAP}
gpu = set()                        # jobids on a GPU partition
for l in out.splitlines():
    f = l.split()
    if len(f) < 4:
        continue
    jid, acct, st, cpu = f[0], f[1], f[2], int(f[3])
    if len(f) > 4:
        names[jid] = f[4]
    if len(f) > 5 and set(f[5].split(",")) & GPU_PARTS:
        gpu.add(jid)
    if acct not in CAP:
        continue
    if jid in camp:
        if st in ("R", "CG"):
            run_cpu[jid] = run_cpu.get(jid, 0) + (0 if jid in gpu else cpu)
            run_tasks[jid] = run_tasks.get(jid, 0) + 1
        elif st == "PD":
            pend.add(jid)
    elif jid not in gpu:
        if st in ("R", "CG"):
            other_run[acct] += cpu
        elif st == "PD":
            other_pend[acct] = True
live = [a for a in active if a[0] in run_tasks or a[0] in pend]
# 2026-12-19: + lm30w8* (age-head v8 test refits); + the W ext + v8 refits of all clusters (lm15w8, lm55aw8, lngc*w8, l47tucw8; generation lh_v8*). 2026-12-17: small test stages first (hypothesis tests lh_*, test-4 DSEP4 variants ld4v*), then submission order
# 2026-12-17: the user's three tests (W Ying-matched, fine-mass DSEP4 and their refits) join the test class
# 2026-12-19 (user: "do the M30 remake with emulator H as the priority"): H jobs (lh_hx*, lm30h8*, and the W comparison fit lm30w8s) first, then the test
# class, then submission order. 2026-12-21 (user wants the 1000-set M30 v8 fit): + lm30w8 (all M30 v8 fits) and lm15w8 in the top tier
# 2026-12-22: the 1-CPU H check (lh_hx_chkfull) waited 25 h behind M15_W8's pending tasks (same tier, later in
# submission order). Top tier is now ranked: H jobs (lh_hx), M30 W8, M30 H8, then M15 W8.
# 2026-12-25 (user: "try your hardest" on the bounds/rescoring tests): + lm30rs (M30 rescoring tests: MF slope, region
# split) after M30 H8 and before M15 W8
# 2026-12-25 (user: "do the 1000 set grid do it asap and make sure it's his box ... it has to be prioritized hard"): lm30vc
# (M30_VCBOX: W8, V&C colours, Ying's box and ages, all sets) FIRST
# 2026-12-27 (user: "Let's do M15 and M55 and NGC 4147 ... pause anyhting currently running. so go up to 480 for these 3
# clusters"): the three *_VCBOX99 fits first (lngc4147vc, lm55avcbox, lm15vcbox9)
# 2026-12-27 (user: "can we test m30 ... 4,000,000 synthetic stars ... let's see what the posterior looks like"): the M30
# 4M-star rescoring (big4m/run_big4m.sh, lm30big4m_f / lm30big4m_b) first; CPUs come from draining NGC6362_W8
# 2026-12-28 (user: run Grid_v2 with DSEP4 in Monte Carlo mode, "use all the 480 cpus and the free ones", "just pause
# everything else i have running atm"): the Grid_v2 track arrays (lgrid2*) first
TOP = ("lgrid2", "lm30big4m", "lngc4147vc", "lm55avcbox", "lm15vcbox9", "lm30vc", "lngc5053vc", "lh_hx", "lm30w8", "lm30h8", "lm30rs", "lm15w8")
def top_rank(n):
    for i, p in enumerate(TOP):
        if n.startswith(p):
            return i / 10
    return None
live.sort(key=lambda a: top_rank(names.get(a[0], "")) if top_rank(names.get(a[0], "")) is not None else (1 if names.get(a[0], "").startswith(("lh_", "ld4v", "lm30wym", "lm30d4f", "lm30w8", "lm15w8", "lm55aw8", "lngc4147w8", "lngc5053w8", "lngc5466w8", "lngc6362w8", "l47tucw8")) else 2))
# 2026-12-17 fix: running tasks are never taken away, so count ALL campaign running CPUs first and share only the
# remaining headroom (growth), small test stages first, then submission order. Total running <= cap by construction.
growth = {}
for acct in CAP:
    camp_run = sum(run_cpu.get(j, 0) for j, ac, _, _ in live if ac == acct)
    growth[acct] = 0 if other_pend[acct] else max(0, CAP[acct] - other_run[acct] - camp_run)
# 2026-12-23 stage-gap reservation (replaces the 12-22 H hold): on 12-23 47Tuc_W8's grid took the CPUs M30_W8's refinement
# freed in the 2 min before M30_W8's bootstrap was submitted, and kept them (23 h workers). While a top-tier fit is between
# Slurm stages (its driver alive, no posterior yet, no job of its name in the queue), arrays ranked below it may not grow,
# for at most 45 min per gap (state/reserve_<prefix> holds the gap start), so a failed fit cannot idle CPUs for long.
import os, time
_D = os.path.dirname(os.path.abspath(sys.argv[1]))
_FITS = "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/fits"
RESERVE = [("lm30w8", "M30_W8", "v8all.pid"), ("lm30h8", "M30_H8", "h8b.pid"), ("lm30vc", "M30_VCBOX", "vcbox.pid"),
           ("lm30vcbox9", "M30_VCBOX99", "vcbox99.pid"),   # 2026-12-25: M30_VCBOX at the 99th percentile, normal caps
           ("lngc5053vc", "NGC5053_VCBOX99", "n5053box99.pid"),   # 2026-12-26: his recipe on NGC 5053, normal caps
           ("lm15w8", "M15_W8", "v8all.pid")]
def _alive(f):
    try:
        os.kill(int(open(os.path.join(_D, f)).read().split()[0]), 0); return True
    except Exception:
        return False
hold_rank = None
for pref, fit, pidf in RESERVE:
    sf = os.path.join(_D, "state", f"reserve_{pref}")
    gap = (_alive(pidf) and not os.path.exists(f"{_FITS}/{fit}_refined/posterior_strict/posterior_summary.csv")
           and not any(n.startswith(pref) for n in names.values()))
    if gap:
        if not os.path.exists(sf):
            open(sf, "w").write(str(time.time()))
        if time.time() - float(open(sf).read() or 0) < 45 * 60:
            r = top_rank(pref)
            hold_rank = r if hold_rank is None else min(hold_rank, r)
    elif os.path.exists(sf):
        os.remove(sf)
# 2026-12-27: the same stage-gap reservation for the M30 4M test (driver big4m/big4m.pid; done = its posterior summary)
_sf = os.path.join(_D, "state", "reserve_lm30big4m")
_gap = (_alive("../big4m/big4m.pid") and not os.path.exists(
    "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/big4m/M30_VCBOX99_4M/post4m_summary.json")
        and not any(n.startswith("lm30big4m") for n in names.values()))
if _gap:
    if not os.path.exists(_sf):
        open(_sf, "w").write(str(time.time()))
    if time.time() - float(open(_sf).read() or 0) < 45 * 60:
        hold_rank = top_rank("lm30big4m") if hold_rank is None else min(hold_rank, top_rank("lm30big4m"))
elif os.path.exists(_sf):
    os.remove(_sf)
# 2026-12-25 boost (user: "Let's use the other 240 until m30 vcbox finishes ... 250 on the free account ... for this test"):
# while M30_VCBOX's driver is alive and it has no posterior, ITS arrays (lm30vc*) may grow up to physics 480 / free 250
# (the physics group cap is 480); every other array keeps the normal caps above. Switches itself off when the fit ends.
BOOST = {"physics": 480, "free": 32}         # free: the account caps each user at 32 (sacctmgr GrpTRES cpu=32)
# 2026-12-25 (user: "you can use all 480 cpus today so the vcbox99 test"): the same boost for M30_VCBOX99 (run_vcbox99.sh)
# 2026-12-27: the three *_VCBOX99 fits (run_box99x3.sh, box99x3.pid) get the same boost while any of them has no posterior
BOX3 = {"lngc4147vc": "NGC4147_VCBOX99", "lm55avcbox": "M55A_VCBOX99", "lm15vcbox9": "M15_VCBOX99"}
box3_left = [p for p, ft in BOX3.items() if not os.path.exists(f"{_FITS}/{ft}_refined/posterior_strict/posterior_summary.csv")]
box3_on = _alive("box99x3.pid") and bool(box3_left)
vc_on = box3_on or any(_alive(pf) and not os.path.exists(f"{_FITS}/{ft}_refined/posterior_strict/posterior_summary.csv")
            for pf, ft in (("vcbox.pid", "M30_VCBOX"), ("vcbox99.pid", "M30_VCBOX99"),
                           ("n5053box99.pid", "NGC5053_VCBOX99")))   # 2026-12-26 (user: "we can go beyond 240 cpus in physics, use 480")
# 2026-12-27 (user: "go up to 480 for the 4mil m30 test please"): while the M30 4M test's driver is alive and its posterior
# summary is missing, its arrays (lm30big4m*) may grow up to physics 480 (free stays 32); every other array keeps the
# normal caps. Switches itself off when the test ends.
big4m_on = _alive("../big4m/big4m.pid") and not os.path.exists(
    "/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits/big4m/M30_VCBOX99_4M/post4m_summary.json")
# 2026-12-28 (user: "just pause everything else i have running atm" for the DSEP4 Grid_v2 run): while the flag file
# driver/PAUSE_FOR_GRID2 exists, EVERY other CPU array gets 0 (held; pause_fit.sh cancelled their running workers and
# released their units) and the Grid_v2 arrays (lgrid2*) may grow to physics 480 / free 32. Resume: delete the flag file.
grid2_on = os.path.exists(os.path.join(_D, "PAUSE_FOR_GRID2"))
growth_hi = {}
for acct in CAP:
    camp_run = sum(run_cpu.get(j, 0) for j, ac, _, _ in live if ac == acct)
    growth_hi[acct] = 0 if other_pend[acct] else max(0, (BOOST if (vc_on or big4m_on or grid2_on) else CAP)[acct] - other_run[acct] - camp_run)
    growth[acct] = min(growth[acct], growth_hi[acct])
# 2026-12-26 (user: "pause the leftover ones: M15_W8 that way we can run NGC5053_VCBOX99 faster"): while NGC5053_VCBOX99's
# driver is alive and it has no posterior, M15_W8's arrays (lm15w8*) get 0 (held: no new tasks; pause_fit.sh cancelled the
# running ones and released their units). Resumes by itself when the posterior exists.
PAUSED = ("lm15w8",) if (_alive("n5053box99.pid")
                         and not os.path.exists(f"{_FITS}/NGC5053_VCBOX99_refined/posterior_strict/posterior_summary.csv")) else ()
# 2026-12-27: while box3_on, EVERY other CPU array gets 0 (held; pause_fit.sh cancelled their running workers), and the
# physics boost (480) is split evenly over the *_VCBOX99 fits that still lack a posterior (each fit: all its arrays
# together <= 480 / n_left physics CPUs), so a fit between stages keeps its share and none starves; free (32) goes in
# rank order. A fit's share passes to the others once its posterior exists.
share = {}
if box3_on:
    for p in box3_left:
        share[p] = max(0, BOOST["physics"] // len(box3_left) - sum(run_cpu.get(j, 0) for j, ac, _, _ in live
                                                                    if ac == "physics" and names.get(j, "").startswith(p)))
for jid, acct, cpt, ntask in live:
    mr = run_tasks.get(jid, 0)
    _r = top_rank(names.get(jid, ''))
    p3 = next((p for p in BOX3 if names.get(jid, '').startswith(p)), None)
    if grid2_on and not names.get(jid, '').startswith("lgrid2") and jid not in gpu:
        print(jid, 0, mr, acct); continue
    if box3_on and p3 is None and jid not in gpu:
        print(jid, 0, mr, acct); continue
    if PAUSED and names.get(jid, '').startswith(PAUSED):
        print(jid, 0, mr, acct); continue
    if hold_rank is not None and (_r is None or _r > hold_rank) and jid not in gpu:
        print(jid, mr, mr, acct); continue
    if jid in gpu:                 # GPU partition: outside the CPU caps, all tasks allowed
        print(jid, ntask, mr, acct); continue
    pool = growth_hi if names.get(jid, "").startswith(("lm30vc", "lngc5053vc", "lm30big4m", "lgrid2") + tuple(BOX3)) else growth
    add = min(max(0, ntask - mr), pool[acct] // cpt) if jid in pend else 0
    if p3 in share and acct == "physics":
        add = min(add, share[p3] // cpt); share[p3] -= add * cpt
    growth[acct] = max(0, growth[acct] - add * cpt); growth_hi[acct] = max(0, growth_hi[acct] - add * cpt)
    print(jid, mr + add, mr, acct)
