"""Read every Grid_v2 status file in parallel (2027-01-01). status.py and health.py read ~455k small files; one at a time on
a busy scratch that took ~2 h per script, and the driver submits jobs only between its hourly scans, so the free array ran
dry. Threads overlap the NFS round trips. A file that vanishes mid-scan (the outage redo renames it) is skipped."""
import os
from concurrent.futures import ThreadPoolExecutor


def _block(args):
    d, with_t = args
    out = []
    try:
        names = os.listdir(d)
    except FileNotFoundError:
        return out
    for n in names:
        if not n.endswith(".txt"):
            continue
        try:
            with open(f"{d}/{n}") as fh:
                t = os.fstat(fh.fileno()).st_mtime if with_t else 0.0
                s = fh.read().split()
        except FileNotFoundError:
            continue
        if s:
            out.append((s, t))
    return out


def read_statuses(G, with_mtime=False, threads=48, blocks=None):
    """[(fields, mtime)] for status/<blk>/<row>.txt; fields = the file's whitespace-split text (row first)."""
    root = f"{G}/status"
    bl = blocks if blocks is not None else sorted(os.listdir(root))
    res = []
    with ThreadPoolExecutor(threads) as ex:
        for o in ex.map(_block, [(f"{root}/{b}", with_mtime) for b in bl]):
            res.extend(o)
    return res
