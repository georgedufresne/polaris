#!/usr/bin/env python3
"""Job specs of the hypothesis tests (lit_fits/hypo/jobs/<name>/job.json + READY), for run_campaign.sh.
    hypo_helper.py next JOBS_DIR        print the name of one runnable job (READY, not DONE/FAILED, all "after" DONE)
    hypo_helper.py field JOBS_DIR NAME  print shell lines: SB=..; NT=..; TM=..; MEM=..; EXP=..; CHK=.. (bad spec: exit 1)"""
import json
import os
import shlex
import sys

cmd, J = sys.argv[1], sys.argv[2]


def state(n):
    d = os.path.join(J, n)
    return "done" if os.path.exists(f"{d}/DONE") else "failed" if os.path.exists(f"{d}/FAILED") else \
        "ready" if os.path.exists(f"{d}/READY") and os.path.exists(f"{d}/job.json") else "wait"


PRIORITY = ["t9", "t1", "t8", "t5", "t6"]      # 2026-12-14: T9 (W in Ying's V&C colours) decides M30/M55; run it first


def rank(n):
    return (next((i for i, t in enumerate(PRIORITY) if f"_{t}_" in n), len(PRIORITY)), n)


if cmd == "next":
    for n in sorted(os.listdir(J), key=rank) if os.path.isdir(J) else []:
        if state(n) != "ready":
            continue
        try:
            spec = json.load(open(os.path.join(J, n, "job.json")))
        except Exception:
            print(n); break                      # unreadable spec: let "field" fail it
        if all(state(a) == "done" for a in spec.get("after", [])):
            print(n); break
elif cmd == "field":
    n = sys.argv[3]
    s = json.load(open(os.path.join(J, n, "job.json")))
    exp = s.get("export", {})
    bad = [k for k, v in exp.items() if "," in str(v) or "," in k]
    if bad or not os.path.exists(s["sbatch"]) or int(s["ntasks"]) < 1:
        print(f"echo bad spec {n}: {bad or s.get('sbatch')}", file=sys.stderr); sys.exit(1)
    print(f"SB={shlex.quote(s['sbatch'])}; NT={int(s['ntasks'])}; TM={shlex.quote(s.get('time', '12:00:00'))}; "
          f"MEM={shlex.quote(s.get('mem', '2G'))}; EXP={shlex.quote(','.join(f'{k}={v}' for k, v in exp.items()))}; "
          f"CHK={shlex.quote(s.get('check', 'true'))}")
