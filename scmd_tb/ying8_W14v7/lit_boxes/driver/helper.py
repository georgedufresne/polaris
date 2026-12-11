#!/usr/bin/env python3
"""Done-check for run_lit.sh.
    helper.py check FILE KEY   exit 0 if FILE is valid JSON holding KEY, or (for .md, KEY '-') ends with END OF REPORT"""
import json
import os
import sys


def check(path, key):
    if not os.path.exists(path):
        return False
    if path.endswith(".md"):
        return open(path, errors="ignore").read().rstrip().endswith("END OF REPORT")
    try:
        d = json.load(open(path))
    except Exception:
        return False
    return isinstance(d, dict) and key in d


if __name__ == "__main__":
    if sys.argv[1] == "check":
        sys.exit(0 if check(sys.argv[2], sys.argv[3]) else 1)
    sys.exit(2)
