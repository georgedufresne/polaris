#!/usr/bin/env python3
"""Print the code cells (and short text outputs) of Jupyter notebooks given as arguments; skips the plotting-style cell."""
import json
import sys

for path in sys.argv[1:]:
    print(f"########## {path}")
    nb = json.load(open(path))
    for i, c in enumerate(nb["cells"]):
        s = "".join(c["source"])
        if "rcParams" in s and "import matplotlib" in s:
            continue
        print(f"---- cell {i} {c['cell_type']}")
        print(s)
        for o in c.get("outputs", []):
            if "text" in o:
                print("OUT:", "".join(o["text"])[:800])
            elif "data" in o and "text/plain" in o["data"]:
                print("OUT:", "".join(o["data"]["text/plain"])[:800])
