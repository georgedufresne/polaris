import json,sys
for f in sys.argv[1:]:
    d=json.load(open(f))
    print('=====',f, d['cluster'])
    for i,a in enumerate(d['ages']):
        print(f"[{i}] {a['short_ref']} | {a['err_text']} | feh {a['feh']} | D: {a['distance']} | E: {a['reddening']} | M: {a['method'][:90]} | mod: {a['models'][:50]} | data: {str(a['data'])[:50]} | T7 {a['in_ying2025_table7']} | {a['absolute_or_relative']} | ver {a['verified_in_original']} | where: {str(a['where'])[:50]} | N: {str(a['notes'])[:160]}")
