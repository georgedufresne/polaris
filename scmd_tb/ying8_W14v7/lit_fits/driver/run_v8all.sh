#!/bin/bash
# 2026-12-19 (user: "let's then redo all the clusters please ... with W ext + v8"; Z: "Ying's Z for his sets"):
# the standard W fits of all 8 clusters with W ext + age head v8 isochrones (emul_W14/gc_v8; README there).
#  0. generator validation (job lh_v8val, submitted by hand): gc_v8/val/check_val_v8.py must pass (good blocks
#     byte-identical to the agehead_v8 e8 files, broken blocks repaired), or nothing else starts;
#  1. generation: one array per cluster, priority order M30, M15, M55A, NGC 4147, 5053, 5466, 6362, 47 Tuc
#     (gen_v8.batch; z-factor 1.0 for Ying's sets, 1.121 for 47 Tuc), all submitted at the start (test class lh_v8g_*);
#  2. per cluster, in parallel: wait for its generation -> check_v8.py (complete + valid runs, age limits; one
#     regeneration round for incomplete runs) -> refit <CL>_W8 (make_lit_setups.py: MIST colours, literature grid, the
#     production setup with ONE change: isochrones; bootstrap 10000; lit_statistics, posterior_lit, collect_results);
#  3. compare_w8.py (v8 vs v7 vs Ying per cluster), polaris push.
# Functions: run_v8test.sh's (= run_tests23.sh's). Progress: driver.log lines "v8 all". Stop: kill this pid
# (driver/v8all.pid) and scancel the lh_v8*, l*w8_* jobs.
# 2026-12-19 (user: "redownload the age head there should be a new one then do another test"): the age-head v8 test.
# CONF1DENCE-W 5fc61d1 (2026-12-18) ships age_head_v8.pt (default) and W ext (the final W v1.4 flow). Its model card:
# age head v6's mass errors made M30-like star-count fits 2-3 Gyr too old; v8 cuts that to <1 Gyr; production used v7.
# Chain (functions below = run_tests23.sh's, with the bootstrap size BOOT_N instead of 10000):
#   1. W isochrones of the 60 fine-mass DSEP4 M30 sets with age head v8 (interim flow: h8) and W ext + v8 (e8)
#      (compare/agehead_v8/gen_v8.py, production generator, production var files, z-factor 1.121); task 0 = b7 (interim
#      flow + v7 through the new package) for set 20814, which must reproduce the production file exactly (check_val.py),
#      or everything is cancelled;
#   2. quick per-set scan of 8 sets (scan_v8.py, b7/h8/e8) -> ks_vs_age_v8.png;
#   3. age limits, then three refits on Ying's box with the M30_WVC setup, ONE change of isochrones each:
#      M30_W8B (production W), M30_W8H (v8 head), M30_W8E (W ext + v8); bootstrap 2000 draws; -> compare_v8.py.
# Jobs carry test-class names (lh_w8*, lm30w8*): the CPU planner serves them first. Progress: driver.log ("v8 test").
# 2026-12-17 (user: "let's try those 3"): tests 2 and 3 on M30, with the functions of run_campaign.sh (its lines before
# "main", minus the pid line), so the campaign driver is not touched.
#   test 2, M30_WYM: W regenerated with Ying's Z and alexcoef 1.0 (compare/ymatch/gen_wym.batch), 200 sets -> age limits
#           -> refit (M30_WVC setup, ONE change: isochrones).
#   test 3, M30_D4F: DSEP4 Monte Carlo ON, Ying's Z, alexcoef/opalcoef2/cocoef 1.0, 52 masses (compare/ymatch/
#           run_d4f.batch), 60 sets -> d4check on the first 5 (Monte Carlo line, var echo, 52 masses, 91 ages; the build is
#           cancelled if they fail) -> final check -> age limits -> refit (same setup, ONE change: isochrones).
# Both chains run in parallel; jobs carry test-class names (lh_*, ld4v*, lm30wym*, lm30d4f*) so the CPU planner serves them
# first. Test 1 (W at Ying's Z, compare/zcheck) runs separately.
# lit_fits campaign driver (2026-12-11). Logout-proof; start from this folder with
#   setsid nohup krenew -K 30 -- bash run_campaign.sh > driver.out 2>&1 < /dev/null &
# Two strands run in parallel:
#  A. agents (headless `claude -p`, Opus 5.5; <= 2 at once counting the other drivers' agents; usage-limit waits):
#     wait for lit_boxes/DRIVER_DONE -> STAT (xhigh) + WHY -> STATCHECK -> STATFIX (-> STATS_FINAL.json) -> WRITE1 (PDF v1).
#  B. Slurm refits with the literature grids (make_lit_setups.py), one at a time, same pipeline as ../run_all2.sh
#     (grid -> KS refinement -> bootstrap -> posteriors), with the CPU caps (240 physics + 32 free) counted over ALL the
#     user's jobs: every array is submitted held with throttle 1 and a daemon releases it / raises ArrayTaskThrottle only
#     to the free CPUs, and never while another job of the user on that account still has pending tasks.
#     Grid and refinement workers are resubmitted until nothing is left (the 23 h worker limit).
# Then posterior_lit.py / collect_results.py for everything, WRITE2 (final PDF), polaris push, DRIVER_DONE.
# Progress: driver.log here. Stop: touch STOP (daemon) and kill the driver; scancel -u f007058 -n <job names l*>.
# 2026-12-14 queue change (user): DSEP4 Monte Carlo builds of M30, M55 (corrected alpha), NGC 4147, NGC 5466 (d4build,
# ../../d4mc) and their sCMD refits (*_D4), the second mock set (mock2, MOCK2 agent), Ying-iso refits of NGC 5053/5466;
# M55_W (old alpha) dropped. Hypothesis tests (user: "do all those tests as long as they're tests"): HYPO1 agent sets
# them up (login-node tests + Slurm job specs in ../hypo/jobs, run by hypo_jobs at every queue checkpoint), test 4 =
# DSEP4 tracks of 5 M30 sets with Ying's build differences (d4var), HYPO2 agent analyses -> ../hypo/HYPOTHESES.md.
set -u
L=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_fits
D=$L/driver
E=$(dirname $L)
B=/dartfs-hpc/scratch/f007058/scmd_tb
K=$B/ks_refine
GC=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
D4=$E/d4mc                                    # DSEP4 Monte Carlo build scripts
DB=/dartfs-hpc/scratch/f007058/ying8_d4mc     # DSEP4 tracks / isochrones / logs per cluster
PY=/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python
CLI=$E/audit/driver/claude
RHOME=/dartfs-hpc/rc/home/8/f007058          # the CLI credentials, ssh keys and ~/notes live in the real home
MODEL=claude-opus-5-5
GMAX=2
export SCMD_PYTHON=$PY HOME=/dartfs-hpc/scratch/f007058 OMP_NUM_THREADS=1
declare -A CAP=([physics]=240 [free]=32)
mkdir -p $D/logs $D/state $L/fits $L/writeup
touch $D/active.txt
cd /dartfs-hpc || exit 1

log() { echo "$(date '+%F %T') $*" >> $D/driver.log; }
ok() { $PY -I $D/helper.py check "$1" "$2"; }

# ------------------------------------------------------------------ CPU caps
cpu_state() {   # ACCOUNT JOBID -> "other_running_cpus other_pending_records my_running_tasks"
    squeue -u f007058 -h -A $1 -o '%F %t %C' 2>/dev/null | awk -v j=$2 '
        $1 == j { if ($2 == "R" || $2 == "CG") mr++; next }
        $2 == "R" || $2 == "CG" { orun += $3 }
        $2 == "PD" { opd++ }
        END { printf "%d %d %d\n", orun + 0, opd + 0, mr + 0 }'
}
throttle_daemon() {
    declare -A last
    while [ ! -e $D/STOP ]; do
        while read -r jid acct cpt ntask; do
            [ -n "${jid:-}" ] || continue
            squeue -h -j $jid -o %i 2>/dev/null | grep -q . || continue
            read -r orun opd mr <<< "$(cpu_state $acct $jid)"
            if [ $opd -gt 0 ]; then allowed=$mr; else allowed=$(( (${CAP[$acct]} - orun) / cpt )); fi
            [ $allowed -gt $ntask ] && allowed=$ntask
            if [ $allowed -lt 1 ]; then
                scontrol hold $jid > /dev/null 2>&1
            else
                scontrol update JobId=$jid ArrayTaskThrottle=$allowed > /dev/null 2>&1
                scontrol release $jid > /dev/null 2>&1
            fi
            if [ "${last[$jid]:-}" != "$allowed" ]; then
                last[$jid]=$allowed
                echo "$(date '+%F %T') throttle $jid ($acct): $allowed tasks (others: $orun CPUs running, $opd pending)" >> $D/throttle.log
            fi
        done < $D/active.txt
        sleep 60
    done
}
submit() {   # ACCOUNT NTASKS CPUS_PER_TASK sbatch-args... -> job id (held; the daemon releases it)
    local acct=$1 n=$2 cpt=$3 j; shift 3
    j=$(sbatch --parsable --hold --account=$acct --array=0-$((n - 1))%1 "$@") || return 1
    echo "$j $acct $cpt $n" >> $D/active.txt
    echo $j
}
jobs_named() { squeue -h -u f007058 -n $1 2>/dev/null | grep -q .; }
run_small() {   # NAME COMMAND... : one 1-CPU job on free (capped), wait for it
    local name=$1 j; shift
    j=$(submit free 1 1 --job-name=$name --mem=16G --time=08:00:00 --output=$D/logs/${name}_%A_%a.out --wrap "$*")
    log "  $name: job $j"
    while jobs_named $name; do sleep 60; done
}

# ------------------------------------------------------------------ pipeline (as ../run_all2.sh)
stall_wait() {   # job name, status function (prints "FINISHED" when nothing is left but failed units)
    local name=$1 fn=$2 last="" t0 s
    t0=$(date +%s)
    while :; do
        s=$($fn)
        echo "$s" | grep -q FINISHED && break
        jobs_named $name || break
        if echo "$s" | grep -q "todo 0"; then
            if [ "$s" != "$last" ]; then last=$s; t0=$(date +%s)
            elif [ $(( $(date +%s) - t0 )) -gt 5400 ]; then log "  stalled 90 min ($s): cancelling $name"; scancel -n $name -u f007058; sleep 30; break; fi
        fi
        sleep 120
    done
}
grid_status() {
    (cd $O/code && $PY -m isochronetoolbox.scmd status --out $O --runs $O/runs.txt 2>/dev/null) | $PY -c "
import ast, sys
lines = sys.stdin.read().splitlines()
d = ast.literal_eval(lines[0]); f = sum('FAILED' in l for l in lines[1:])
print(f\"done {d['done']} claimed {d['claimed']} failed {f} todo {d['todo']}\" + (' FINISHED' if d['todo'] == 0 and d['claimed'] == f else ''))"
}
refine_status() {
    $PY $K/refine.py $O status 2>/dev/null | tail -1 | $PY -c "
import ast, sys
d = ast.literal_eval(sys.stdin.read().strip())
print(f\"done {d['done']} claimed {d['claimed']} failed {d.get('errors', 0)} todo {d['todo']}\" + (' FINISHED' if d['todo'] == 0 and d['claimed'] <= d.get('errors', 0) else ''))"
}
drop_unrefined() {   # as ../run_all2.sh
    [ -f $O/runs_all.txt ] || cp $O/runs.txt $O/runs_all.txt
    $PY - <<PYEOF >> $D/driver.log
import glob, os
O = "$O"
runs = [int(x) for x in open(f"{O}/runs.txt").read().split()]
bad = []
for r in runs:
    keys = {os.path.basename(d) for d in glob.glob(f"{O}/claims/{r}_*")}
    keys |= {os.path.basename(f)[:-7] for f in glob.glob(f"{O}/units/{r}/*.ks.csv")}
    if not keys or any(not os.path.exists(f"{O}/units/{r}/{k}.ks.csv") or not os.path.exists(f"{O}/refine/units/{r}/{k}.csv")
                       for k in keys):
        bad.append(r)
open(f"{O}/runs.txt", "w").write("".join(f"{r}\\n" for r in runs if r not in bad))
open(f"{O}/runs_dropped.txt", "a").write("".join(f"{r}\\n" for r in bad))
print(f"  runs with a failed or unrefined unit dropped: {len(bad)} {bad}; runs left {len(runs) - len(bad)}")
PYEOF
}
workers() {   # JOBNAME KIND(grid|refine): submit physics 240 + free 32 (held; capped by the daemon)
    local n=$1 kind=$2 j1 j2
    if [ $kind = grid ]; then
        j1=$(cd $O/code && submit physics 240 1 --job-name=$n --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
        j2=$(cd $O/code && submit free 32 1 --job-name=$n --output=$O/logs/%A_%a.out scripts/scmd_worker.sbatch $O $O/runs.txt --max-hours 23)
    else
        j1=$(submit physics 240 1 --export=ALL --job-name=$n --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $O/age_limits.json)
        j2=$(submit free 32 1 --export=ALL --job-name=$n --output=$O/refine/logs/%A_%a.out $K/refine.sbatch $O $O/age_limits.json)
    fi
    log "  $kind jobs $j1 $j2"
}

fit_dir() {   # O CLUSTER FITNAME [VAR_TEMPLATE] [PRIOR_FIT] : one fit, restartable (finished stages are skipped)
    O=$1; local cl=$2 f=$3 var=${4:-} pfit=${5:-} V=${1}_refined J round
    J=l$(echo $f | tr 'A-Z' 'a-z' | tr -cd 'a-z0-9' | cut -c1-9)
    export TUC_AGE_LIMITS=$O/age_limits.json
    mkdir -p $O/logs $O/refine/logs $O/refine/claims
    [ -e $O/code ] || ln -s $B/m15_final_W14v7_1000/code $O/code
    if [ -s $V/posterior_strict/posterior_summary.csv ]; then log "$f: posteriors exist, skipping the Slurm stages"; else
    log "################ $f ($O)"
    round=0
    until grid_status | grep -q FINISHED; do
        round=$((round + 1)); [ $round -gt 8 ] && { log "$f: grid unfinished after 8 rounds: $(grid_status)"; return 1; }
        jobs_named ${J}_g || workers ${J}_g grid
        stall_wait ${J}_g grid_status
        sleep 60; jobs_named ${J}_g && { scancel -n ${J}_g -u f007058; sleep 30; }
        grid_status | grep -q "todo 0" && break
    done
    log "$f: grid done: $(grid_status)"
    (cd $O/code && $PY -m isochronetoolbox.scmd collect --out $O 2>&1 | grep -v Warn >> $D/driver.log)
    if [ ! -s $O/combined_2d_ks_results_refined.csv ]; then
        round=0
        until refine_status | grep -q FINISHED; do
            round=$((round + 1)); [ $round -gt 8 ] && { log "$f: refinement unfinished after 8 rounds: $(refine_status)"; return 1; }
            jobs_named ${J}_r || workers ${J}_r refine
            stall_wait ${J}_r refine_status
            sleep 30; jobs_named ${J}_r && { scancel -n ${J}_r -u f007058; sleep 30; }
            refine_status | grep -q "todo 0" && break
        done
        log "$f: refinement done: $(refine_status)"
        drop_unrefined
        $PY $K/refine.py $O merge >> $D/driver.log 2>&1 || { log "$f: merge failed"; return 1; }
    fi
    mkdir -p $V/logs $V/analysis
    cp $O/setup.json $O/runs.txt $O/age_limits.json $V/
    $PY -c "import json; s = json.load(open('$V/setup.json')); s.update(json.load(open('$O/refine/setup_override.json'))); json.dump(s, open('$V/setup.json', 'w'), indent=1)"
    [ -e $V/code ] || ln -s $B/m15_final_W14v7_1000/code $V/code
    [ -s $V/combined_2d_ks_results.csv ] || cp $O/combined_2d_ks_results_refined.csv $V/combined_2d_ks_results.csv
    if [ ! -s $V/bootstrap_2d_ks_results.csv ]; then
        local CELL j1 j2
        CELL=$($PY - <<PYEOF
import json, pandas as pd
lim = {int(k): v for k, v in json.load(open("$O/age_limits.json")).items()}
g = pd.read_csv("$V/combined_2d_ks_results.csv", usecols=["simulation_id", "age_gyr", "distance_modulus", "extinction_ebv", "ks_statistic"])
g = g[g.age_gyr < g.simulation_id.map(lim) - 1e-6]
r = g.loc[g.ks_statistic.idxmin()]
print(f"{int(r.simulation_id)}:{r.age_gyr:.4f}:{r.distance_modulus:.4f}:{r.extinction_ebv:.4f}")
PYEOF
)
        log "$f: bootstrap at $CELL"
        j1=$(cd $O/code && submit physics 240 1 --export=ALL --time=03:00:00 --job-name=${J}_b --output=$V/logs/boot_%A_%a.out scripts/scmd_bootstrap.sbatch $V --cell $CELL --n ${BOOT_N:-10000} --ntasks 272 --task-offset 0 --fresh-reference)
        j2=$(cd $O/code && submit free 32 1 --export=ALL --time=03:00:00 --job-name=${J}_b --output=$V/logs/boot_%A_%a.out scripts/scmd_bootstrap.sbatch $V --cell $CELL --n ${BOOT_N:-10000} --ntasks 272 --task-offset 240 --fresh-reference)
        log "  bootstrap jobs $j1 $j2"
        until [ "$(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l)" -ge 272 ]; do jobs_named ${J}_b || break; sleep 60; done
        sleep 30; scancel -n ${J}_b -u f007058 2>/dev/null
        log "$f: bootstrap parts $(ls $V/bootstrap/part_*.csv 2>/dev/null | wc -l)"
        (cd $O/code && $PY -m isochronetoolbox.scmd bootstrap-collect --out $V 2>&1 | grep -v Warn >> $D/driver.log)
    fi
    LIT_VAR=${var:-} ; [ -n "$var" ] && export LIT_VAR || unset LIT_VAR
    $PY $L/lit_statistics.py $V $cl 2>&1 | grep -v Warn > $V/statistics.txt
    unset LIT_VAR
    $PY $E/ying8_best3_and_null.py $V $cl "$f (lit_fits)" > /dev/null 2>&1
    $PY $B/refined_plots.py $V $O/age_limits.json "$f (lit_fits)" > /dev/null 2>&1
    log "$f: $(grep -m1 -A0 'strict' $V/statistics.txt | head -1)"
    awk -F, '$1=="age" {printf "strict age %.2f +- %.2f (runs %s)\n", $2, $7, $9}' $V/posterior_strict/posterior_summary.csv >> $D/driver.log
    fi
    post_lit $V $f "$var" "$pfit"
}
post_lit() {   # V FIT [VAR] [PRIOR_FIT]: literature-prior posterior and the results table, once the statistics are final
    [ -s $L/STATS_FINAL.json ] && [ -s $L/posterior_lit.py ] || return 0
    local pf=${4:-$2}; case $pf in mock_*) pf=NGC4147_W ;; esac    # first mocks: NGC 4147's prior; mock2: truth.json prior_fit
    $PY $L/posterior_lit.py $1 $pf ${3:+--var $3} >> $D/logs/posterior_lit.log 2>&1 && log "$2: posterior_lit done" \
        || log "$2: posterior_lit FAILED (see logs/posterior_lit.log)"
    $PY $L/collect_results.py >> $D/logs/collect_results.log 2>&1 || log "collect_results FAILED"
}

# ------------------------------------------------------------------ prerequisites of some refits
prep_yingiso() {   # CLUSTER: his Zenodo isochrones in our format (tests/convert_ying_iso.py), as NGC4147_yingiso
    local c=$1
    [ -s $L/fits/${c}_yingiso.runs ] && return 0
    log "$c: converting Ying's isochrones"
    run_small lconv$c "$PY $E/tests/convert_ying_iso.py $c $E/fits/$c/runs_all.txt"
    for r in $(cat $E/fits/$c/runs_all.txt); do [ -s $E/iso_ying/$c/$r/ying_cmd.$r ] && echo $r; done > $L/fits/${c}_yingiso.runs.tmp
    if [ -s $E/iso_ying/$c/age_limits_ying.json ] && [ -s $L/fits/${c}_yingiso.runs.tmp ]; then
        mv $L/fits/${c}_yingiso.runs.tmp $L/fits/${c}_yingiso.runs; log "$c: $(wc -l < $L/fits/${c}_yingiso.runs) Ying-iso runs"
    else log "$c: conversion FAILED (see logs/lconv${c}_*.out)"; return 1; fi
}
prep_m55a() {   # W isochrones of the alpha-corrected M55 sets, completeness check (one retry), age limits
    [ -s $L/fits/M55A_W.runs ] && [ -s $L/fits/M55A_W.age_limits.json ] && return 0
    local try n j1 j2
    for try in 1 2 3; do
        if [ $try -eq 1 ] && [ ! -d $GC/iso_m55aw1000 ]; then (cd $GC && $PY check_iso.py m55aw1000 > /dev/null 2>&1)
        else run_small lm55achk "cd $GC && $PY check_iso.py m55aw1000"; fi      # reads ~130 GB: not on the login node
        n=$(cat $GC/incomplete_m55aw1000.txt 2>/dev/null | wc -l)
        [ -s $GC/complete_m55aw1000.txt ] && [ $n -eq 0 ] && break
        [ $try -eq 3 ] && break
        cp $GC/incomplete_m55aw1000.txt $GC/retry_m55aw1000.txt
        log "M55A: generating W isochrones for $n runs (round $try)"
        j1=$(submit physics 60 4 --export=ALL,NT=68,OFFSET=0,RUNLIST=$GC/retry_m55aw1000.txt --output=$GC/logs/gen_m55a_%A_%a.out $D/gen_m55a.batch)
        j2=$(submit free 8 4 --export=ALL,NT=68,OFFSET=60,RUNLIST=$GC/retry_m55aw1000.txt --output=$GC/logs/gen_m55a_%A_%a.out $D/gen_m55a.batch)
        log "  generation jobs $j1 $j2"
        while jobs_named lm55a_gen; do sleep 120; done
    done
    run_small lm55achk "cd $GC && $PY check_iso.py m55aw1000"
    [ -s $GC/complete_m55aw1000.txt ] || { log "M55A: no complete isochrones"; return 1; }
    cp $GC/complete_m55aw1000.txt $L/fits/M55A_W.runs
    log "M55A: $(wc -l < $L/fits/M55A_W.runs) complete runs ($(cat $GC/incomplete_m55aw1000.txt | wc -l) incomplete); age limits"
    run_small lm55alim "$PY $GC/age_limits_W.py '$GC/iso_m55aw1000/{run}/isos/isochrones_example.txt' $L/fits/M55A_W.runs $L/fits/M55A_W.age_limits.json 17.0 8.0"
    [ -s $L/fits/M55A_W.age_limits.json ] || { log "M55A: age limits FAILED"; return 1; }
}

varof() {   # FIT -> var-file template for the statistics / posterior (empty = the cluster default)
    case $1 in
        M55A_*) echo "$GC/m55a_1000/var/varfeh-190.{run}" ;;
        M15_D4VC) echo "/dartfs-hpc/scratch/f007058/M15/dsep4/var/varfeh-227.{run}" ;;
        47Tuc_*) echo "/dartfs-hpc/scratch/f007058/scmd_tb/tuc_d4v2_build/var/varfeh-077.{run}" ;;
        *) echo "" ;;
    esac
}
refit() {   # FIT
    local f=$1 cl=${1%%_*}
    [ $cl = M55A ] && cl=M55
    case $f in
        M30_yingiso|M55_yingiso|NGC5053_yingiso|NGC5466_yingiso) prep_yingiso $cl || return 1 ;;
        *_D4) [ -s $L/fits/${f%_D4}_D4.runs ] && [ -s $L/fits/${f%_D4}_D4.age_limits.json ] || { log "$f: no validated DSEP4 runs"; return 1; } ;;
        M55A_W|M55A_WVC) prep_m55a || return 1 ;;
        *_D4VC) [ "${f%_D4VC}" = M15 ] || [ "${f%_D4VC}" = 47Tuc ] || { [ -s $L/fits/${f%VC}.runs ] && [ -s $L/fits/${f%VC}.age_limits.json ]; } || { log "$f: no validated DSEP4 runs"; return 1; } ;;
    esac
    $PY $L/make_lit_setups.py $f >> $D/driver.log 2>&1 || { log "$f: setup FAILED"; return 1; }
    fit_dir $L/fits/$f $cl $f "$(varof $f)"
}
mocks() {   # statistics injection-recovery mocks prepared by the STAT agent (lit_fits/mock/<name>/READY)
    local m
    for m in $L/mock/*/READY; do
        [ -e "$m" ] || continue
        m=$(dirname $m)
        [ -s $m/refine/setup_override.json ] || { mkdir -p $m/refine; cp $L/fits/NGC4147_W/refine/setup_override.json $m/refine/; }
        fit_dir $m NGC4147 mock_$(basename $m) || continue
        [ -s $L/mock_check.py ] && $PY $L/mock_check.py ${m}_refined >> $D/driver.log 2>&1
    done
}

d4build() {   # CL: DSEP4 Monte Carlo tracks + isochrones of the cluster's 1000 W var sets (../../d4mc), validated, age limits
    local cl=$1 key feh vd
    case $cl in
        M30) key=m30; feh=-2.31; vd=$GC/m30_1000/var ;;
        M55A) key=m55a; feh=-1.90; vd=$GC/m55a_1000/var ;;
        NGC4147) key=ngc4147; feh=-1.82; vd=$GC/ngc4147_1000/var ;;
        NGC5466) key=ngc5466; feh=-2.00; vd=$GC/ngc5466_1000/var ;;
        *) log "d4build: unknown cluster $cl"; return 1 ;;
    esac
    local C=$DB/$cl RL=$GC/runs_${key}w1000.txt round todo n np nf j1 j2
    [ -s $L/fits/${cl}_D4.runs ] && [ -s $L/fits/${cl}_D4.age_limits.json ] && { log "$cl D4: built already"; return 0; }
    mkdir -p $C/tracks $C/iso $C/logs/mass $C/work
    local exp="ALL,CL=$cl,FEH=$feh,VARDIR=$vd,T=$C/tracks,O=$C/iso,LOGS=$C/logs,WORK=$C/work"
    log "################ $cl DSEP4 Monte Carlo build ($C; var $vd)"
    for round in 1 2; do
        todo=$C/todo_$round.txt
        for r in $(cat $RL); do [ -s $C/iso/$r/isos/isochrones_example.txt ] || echo $r; done > $todo
        [ -s $todo ] || break
        n=$(wc -l < $todo); nf=$(( n / 10 )); np=$(( n - nf ))
        if ! jobs_named ld4$cl; then
            j1=$(submit physics $np 1 --job-name=ld4$cl --output=$C/logs/%A_%a.out --export=$exp,RUNLIST=$todo,OFFSET=0 $D4/run_d4mc.batch)
            j2=""; [ $nf -gt 0 ] && j2=$(submit free $nf 1 --job-name=ld4$cl --output=$C/logs/%A_%a.out --export=$exp,RUNLIST=$todo,OFFSET=$np $D4/run_d4mc.batch)
            log "  $cl D4 round $round: $n runs, jobs $j1 $j2"
        fi
        if [ ! -e $C/VALIDATED ]; then    # the first finished runs must show Monte Carlo on, their var files, 39 masses, 91 ages
            until [ "$(ls $C/iso/*/isos/isochrones_example.txt 2>/dev/null | wc -l)" -ge 8 ] || ! jobs_named ld4$cl; do sleep 300; done
            if $PY $D4/d4check.py $C $vd $feh --min 5 >> $D/driver.log 2>&1; then
                touch $C/VALIDATED; log "  $cl D4: first runs validated (Monte Carlo line, var files, 39 masses, 91 ages)"
            else
                log "  $cl D4: VALIDATION FAILED on the first runs; cancelling this build (see the d4check lines above)"
                scancel -n ld4$cl -u f007058; return 1
            fi
        fi
        while jobs_named ld4$cl; do sleep 300; done
        log "  $cl D4 round $round finished: $(ls $C/iso/*/isos/isochrones_example.txt 2>/dev/null | wc -l) runs with isochrones"
    done
    run_small ld4chk$cl "$PY $D4/d4check.py $C $vd $feh --min 50 --write-runs $L/fits/${cl}_D4.runs > $C/d4check_final.txt 2>&1"
    log "  $cl D4 final check: $(head -1 $C/d4check_final.txt 2>/dev/null)"
    [ -s $L/fits/${cl}_D4.runs ] || { log "  $cl D4: no passing runs"; return 1; }
    run_small ld4lim$cl "$PY $GC/age_limits_W.py '$C/iso/{run}/isos/isochrones_example.txt' $L/fits/${cl}_D4.runs $L/fits/${cl}_D4.age_limits.json 17.0 8.0"
    [ -s $L/fits/${cl}_D4.age_limits.json ] || { log "  $cl D4: age limits FAILED"; return 1; }
    log "  $cl D4: $(wc -l < $L/fits/${cl}_D4.runs) validated runs, age limits written"
}
mocks2() {   # second mock set (MOCK2 agent, lit_fits/mock2/<name>/READY): run every READY mock (finished ones are skipped)
    local m t cl pf fv
    for m in $L/mock2/*/READY; do
        [ -e "$m" ] || continue
        m=$(dirname $m); t=$m/truth.json
        cl=$($PY -c "import json; print(json.load(open('$t'))['cluster'])")
        pf=$($PY -c "import json; print(json.load(open('$t'))['prior_fit'])")
        fv=$($PY -c "import json; print(json.load(open('$t')).get('fit_var', ''))")
        fit_dir $m $cl mock2_$(basename $m) "$fv" "$pf" || continue
        [ -s $L/mock2_check.py ] && $PY $L/mock2_check.py ${m}_refined >> $D/driver.log 2>&1
    done
}

H=$L/hypo
d4var() {   # test 4: DSEP4 Monte Carlo tracks of 5 M30 sets with Ying's build differences; submitted once, not waited for
    local v exp extra
    for v in alex15 mz alex15mz; do
        local C=$DB/M30_t4$v
        [ -e $C/SUBMITTED ] && continue
        mkdir -p $C/tracks $C/iso $C/logs/mass $C/work
        extra=""; case $v in *mz) extra=",GETZ=$D4/gs98getz_martin" ;; esac
        exp="ALL,CL=M30_t4$v,FEH=-2.31,VARDIR=$GC/m30_1000_t4$v/var,T=$C/tracks,O=$C/iso,LOGS=$C/logs,WORK=$C/work,RUNLIST=$D4/test4_runs_m30.txt,OFFSET=0$extra"
        j=$(submit physics 5 1 --job-name=ld4v$v --output=$C/logs/%A_%a.out --export=$exp $D4/run_d4mc.batch) && touch $C/SUBMITTED
        log "test 4: M30 DSEP4 variant $v submitted ($j; 5 sets)"
    done
}
hypo_jobs() {   # run every READY hypothesis-test stage (lit_fits/hypo/jobs/<name>) whose "after" stages are DONE; blocking
    local n SB NT TM MEM EXP CHK np nf j1 j2
    while n=$($PY $D/hypo_helper.py next $H/jobs) && [ -n "$n" ]; do
        local Hj=$H/jobs/$n
        if ! eval "$($PY $D/hypo_helper.py field $H/jobs $n)"; then log "hypo $n: bad job.json -> FAILED"; touch $Hj/FAILED; continue; fi
        mkdir -p $Hj/logs
        nf=$(( NT / 10 )); np=$(( NT - nf ))
        if ! jobs_named lh_$n; then
            j1=$(submit physics $np 1 --job-name=lh_$n --time=$TM --mem=$MEM --output=$Hj/logs/%A_%a.out --export=ALL,$EXP,TASK_OFFSET=0 $SB)
            j2=""; [ $nf -gt 0 ] && j2=$(submit free $nf 1 --job-name=lh_$n --time=$TM --mem=$MEM --output=$Hj/logs/%A_%a.out --export=ALL,$EXP,TASK_OFFSET=$np $SB)
            log "hypo $n: $NT tasks, jobs $j1 $j2"
        fi
        while jobs_named lh_$n; do sleep 120; done
        if (cd $Hj && bash -c "$CHK") >> $Hj/check.log 2>&1; then touch $Hj/DONE; log "hypo $n: DONE"
        else touch $Hj/FAILED; log "hypo $n: check failed -> FAILED (see $Hj/check.log)"; fi
    done
}
hypo2() {   # the analysis agent, once the test stages, test 4 and the M30 DSEP4 build are done
    local t=0
    until [ -s $H/PREP_DONE.json ] || [ $t -ge 144 ]; do sleep 300; t=$((t + 1)); done
    hypo_jobs
    while jobs_named ld4valex15 || jobs_named ld4vmz || jobs_named ld4valex15mz; do sleep 300; done
    (pool "HYPO2|$H/HYPOTHESES.md|-|high")
}

# ------------------------------------------------------------------ agents (as ../../lit_boxes/driver/run_lit.sh)
nrunning() { pgrep -fc "ying8_W14v7/audit/driver/claude -p"; }
wait_for_reset() {
    local when target now
    when=$(grep -ohE "resets [^(\"]*" "$@" 2>/dev/null | tail -1 | sed 's/^resets //; s/[[:space:]·]*$//')
    now=$(date +%s); target=$(date -d "$when" +%s 2>/dev/null || echo "")
    [ -z "$target" ] && target=$((now + 1800))
    [ "$target" -le "$now" ] && target=$((target + 86400))
    [ $((target - now)) -gt 90000 ] && target=$((now + 1800))
    target=$((target + 240))
    log "usage limit ('$when'): waiting until $(date -d @$target '+%F %T')"
    while [ "$(date +%s)" -lt "$target" ]; do krenew -H 300 2>/dev/null; sleep 60; done
}
run_agent() {   # name done_file done_key effort
    local name=$1 df=$2 key=$3 effort=$4 pf=$D/prompts/$1.txt
    local sf=$D/state/$name.sid lf=$D/logs/$name fails=0 n=0 o e rc
    while true; do
        if ok "$df" "$key"; then log "$name: done"; return 0; fi
        krenew -H 300 2>/dev/null
        n=$((n + 1)); o=$lf.$n.json; e=$lf.$n.err
        if [ -s "$sf" ]; then
            log "$name: resuming (run $n)"
            HOME=$RHOME $CLI -p "You were interrupted (usage limit, error or early stop) before finishing. Continue your task from where you stopped: re-read your report file and work files, finish the remaining items, and write the required output files exactly as instructed in your first message." \
                --resume "$(cat $sf)" --model $MODEL --effort $effort --permission-mode auto --permission-prompts none \
                --output-format json > $o 2> $e < /dev/null
        else
            uuidgen > $sf
            log "$name: starting (session $(cat $sf), effort $effort)"
            HOME=$RHOME $CLI -p "$(cat $pf)" --session-id "$(cat $sf)" --model $MODEL --effort $effort --permission-mode auto \
                --permission-prompts none --output-format json > $o 2> $e < /dev/null
        fi
        rc=$?
        if ok "$df" "$key"; then log "$name: done (run $n)"; return 0; fi
        if grep -qiE "hit your [^\"]*limit|usage limit|limit reached|resets [0-9]" $o $e 2>/dev/null; then wait_for_reset $o $e; continue; fi
        fails=$((fails + 1))
        log "$name: run $n ended without its output (exit $rc, fail $fails): $(head -c 300 $e | tr '\n' ' ') $(tail -c 300 $o | tr '\n' ' ')"
        [ $fails -ge 5 ] && { log "$name: GAVE UP after $fails failures"; return 1; }
        sleep 300
    done
}
pool() {   # items "name|done_file|done_key|effort", <= 2 at once and <= GMAX agents over all drivers
    local it name df key effort
    for it in "$@"; do
        while [ "$(jobs -rp | wc -l)" -ge 2 ] || [ "$(nrunning)" -ge $GMAX ]; do sleep 60; done
        IFS='|' read -r name df key effort <<< "$it"
        run_agent "$name" "$df" "$key" "$effort" &
        sleep 60
    done
    wait
}
push() { HOME=$RHOME /dartfs-hpc/rc/lab/C/ChaboyerB/george/polaris/push_code.sh "$1" >> $D/driver.log 2>&1 || log "polaris push failed"; }
agents() {
    $PY $D/make_prompts.py > /dev/null
    local t=0
    until [ -e $E/lit_boxes/DRIVER_DONE ] || [ $t -ge 240 ]; do sleep 60; t=$((t + 1)); done
    log "agents: lit_boxes $( [ -e $E/lit_boxes/DRIVER_DONE ] && echo finished || echo 'NOT finished (going on)')"
    pool "STAT|$L/STATS.md|-|xhigh" "WHY|$L/WHY.md|-|high"
    pool "STATCHECK|$L/STATCHECK.md|-|high"
    pool "STATFIX|$L/STATS_FINAL.json|ok|high"
    pool "MOCK2|$L/mock2/ALL_READY.json|ok|high" "HYPO1|$H/PREP_DONE.json|ok|high"
    pool "BCVAL|$L/bcval/BCVAL.md|-|high"
    pool "BCVAL2|$L/bcval/BCVAL2.md|-|high"
    # refits that finished before the statistics were final
    for v in $L/fits/*_refined; do
        [ -s $v/posterior_strict/posterior_summary.csv ] || continue
        f=$(basename $v _refined)
        post_lit $v $f "$(varof $f)"
    done
    [ -s $L/STATS_FINAL.json ] && $PY $L/collect_results.py >> $D/logs/collect_results.log 2>&1
    pool "WRITE1|$L/writeup/v1_done.json|pdf|high"
    push "ying8_W14v7 lit_fits: statistics (posterior_lit), M30/M55/M15-W diagnosis, LaTeX summary v1"
}


echo $$ > $D/v8all.pid
H=$L/compare/agehead_v8
G8=/dartfs-hpc/scratch/f007058/emul_W14/gc_v8
GC7=/dartfs-hpc/scratch/f007058/emul_W14/gc_v7
small() {   # NAME COMMAND...: one 1-CPU physics job in the test class, wait for it
    local name=$1 j; shift
    j=$(submit physics 1 1 --job-name=$name --mem=16G --time=08:00:00 --output=$G8/logs/${name}_%A_%a.out --wrap "$*")
    log "  $name: job $j"; while jobs_named $name; do sleep 60; done
}
# key fit z-factor top-age
CL8="m30w1000 M30_W8 1.0 17.0
m15w1000 M15_W8 1.0 17.0
m55aw1000 M55A_W8 1.0 17.0
ngc4147w1000 NGC4147_W8 1.0 17.0
ngc5053w1000 NGC5053_W8 1.0 17.0
ngc5466w1000 NGC5466_W8 1.0 17.0
ngc6362w1000 NGC6362_W8 1.0 17.0
47tuc 47Tuc_W8 1.121 14.0"
gen8() {   # KEY ZF RUNLIST : generation array, 5 runs per task, ~88 % physics / 12 % free
    local key=$1 zf=$2 rl=$3 n nt np nf j1 j2=""
    n=$(wc -l < $rl); nt=$(( (n + 4) / 5 )); nf=$(( nt / 8 )); np=$(( nt - nf ))
    local ex="ALL,CLUSTER=$key,ZF=$zf,NT=$nt,RUNLIST=$rl"
    j1=$(submit physics $np 1 --job-name=lh_v8g_$key --output=$G8/logs/gen_${key}_%A_%a.out --export=$ex,OFFSET=0 $G8/gen_v8.batch)
    [ $nf -gt 0 ] && j2=$(submit free $nf 1 --job-name=lh_v8g_$key --output=$G8/logs/gen_${key}_%A_%a.out --export=$ex,OFFSET=$np $G8/gen_v8.batch)
    log "v8 all: $key generation ($n runs, $nt tasks, z-factor $zf): jobs $j1 $j2"
}
chain8() {   # KEY FIT ZF TOP : wait for the generation, check (one regeneration round), refit
    local key=$1 fit=$2 zf=$3 top=$4 try n
    for try in 1 2; do
        while jobs_named lh_v8g_$key; do sleep 300; done
        small lh_v8chk_$key "cd $G8 && $PY check_v8.py $key $GC7/runs_$key.txt $top > $G8/check_$key.txt 2>&1"
        log "v8 all: $(tail -1 $G8/check_$key.txt)"
        n=$(cat $G8/incomplete_$key.txt 2>/dev/null | wc -l)
        [ $n -eq 0 ] || [ $try -eq 2 ] && break
        awk '{print $1}' $G8/incomplete_$key.txt > $G8/retry_$key.txt
        gen8 $key $zf $G8/retry_$key.txt
    done
    [ -s $G8/runs_ok_$key.txt ] && [ -s $G8/age_limits_$key.json ] || { log "v8 all: $key no usable runs"; return 1; }
    refit $fit
}
log "=== v8 all-cluster refit start (pid $$)"
while jobs_named lh_v8val; do sleep 120; done
if $PY $G8/val/check_val_v8.py > $G8/val/check_val_v8.txt 2>&1; then log "v8 all: $(tail -1 $G8/val/check_val_v8.txt)"
else log "v8 all: generator validation FAILED ($(tail -1 $G8/val/check_val_v8.txt)); stopping"; exit 1; fi
while read key fit zf top; do gen8 $key $zf $GC7/runs_$key.txt; done <<< "$CL8"
while read key fit zf top; do ( chain8 $key $fit $zf $top || log "v8 all: $fit FAILED" ) & sleep 5; done <<< "$CL8"
wait
[ -s $G8/compare_w8.py ] && $PY $G8/compare_w8.py > $G8/compare_w8.txt 2>&1 && log "v8 all: compare_w8 done"
push "lit_fits: all clusters refit with W ext + age head v8 (gc_v8)"
log "=== v8 all end"
