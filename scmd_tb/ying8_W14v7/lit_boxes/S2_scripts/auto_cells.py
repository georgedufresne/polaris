import json, glob, sys
sys.path.insert(0, sys.path[0])
from cells import clean, meth
for f in sorted(glob.glob('L[1-9]_*.json')):
    d = json.load(open(f))
    for i, a in enumerate(d['ages']):
        if a['short_ref'].startswith(('Ying', 'this work')): continue
        print(f"{f[:2]}:{i:2d} {a['short_ref'][:16]:16s} D[{clean(a['distance'])}] E[{clean(a['reddening'])}] M[{meth(a['method'])}]")
