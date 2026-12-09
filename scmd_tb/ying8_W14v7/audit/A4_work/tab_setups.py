import json, os, sys
B = "/dartfs-hpc/scratch/f007058/scmd_tb/"
fits = {
 "M15_D4": "m15_final_mc", "M15_D4r": "m15_final_mc_refined",
 "M15_W": "m15_final_W14v7_1000", "M15_Wr": "m15_final_W14v7_1000_refined",
 "M15_Yi": "m15_final_yingiso", "M15_Yir": "m15_final_yingiso_refined",
 "Tuc_D4": "tuc_final_mc", "Tuc_D4r": "tuc_final_mc_refined",
 "Tuc_W": "tuc_final_W14v7", "Tuc_Wr": "tuc_final_W14v7_refined",
}
for cl in ["M30","M55","NGC4147","NGC4147_yingiso","NGC5053","NGC5466","NGC6362"]:
    fits[cl] = "ying8_W14v7/fits/" + cl
    if cl != "M30":
        fits[cl + "_r"] = "ying8_W14v7/fits/" + cl + "_refined"
S = {}
for k, d in fits.items():
    with open(B + d + "/setup.json") as f:
        S[k] = json.load(f)
keys = []
for k in S:
    for kk in S[k]:
        if kk not in keys: keys.append(kk)
def short(v):
    if isinstance(v, list) and len(v) > 6 and all(isinstance(x, (int, float)) for x in v):
        return f"[{v[0]}..{v[-1]} n={len(v)} step={round(v[1]-v[0],4)}]"
    s = json.dumps(v)
    s = s.replace("/dartfs-hpc/scratch/f007058/", "$S/")
    return s
mode = sys.argv[1] if len(sys.argv) > 1 else "all"
# keys identical everywhere
same, diff = [], []
for kk in keys:
    vals = [json.dumps(S[k].get(kk, "<MISSING>")) for k in S]
    (same if len(set(vals)) == 1 else diff).append(kk)
print("KEYS IDENTICAL IN ALL", len(S), "SETUPS:")
for kk in same:
    print(f"  {kk} = {short(S['M15_D4'][kk])}")
print()
print("KEYS THAT DIFFER:")
for kk in diff:
    print(f"== {kk}")
    for k in S:
        print(f"   {k:20s} {short(S[k].get(kk, '<MISSING>'))}")
# refined vs unrefined
print()
print("REFINED vs BASE differences:")
pairs = [("M15_D4","M15_D4r"),("M15_W","M15_Wr"),("M15_Yi","M15_Yir"),("Tuc_D4","Tuc_D4r"),("Tuc_W","Tuc_Wr")] + [(c, c+"_r") for c in ["M55","NGC4147","NGC4147_yingiso","NGC5053","NGC5466","NGC6362"]]
for a, b in pairs:
    dd = [kk for kk in set(S[a]) | set(S[b]) if json.dumps(S[a].get(kk)) != json.dumps(S[b].get(kk))]
    print(f"  {a} vs {b}: " + ("; ".join(f"{kk}: {short(S[a].get(kk))} -> {short(S[b].get(kk))}" for kk in dd) if dd else "identical"))
