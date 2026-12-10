#!/usr/bin/env python3
"""Helper for run_audit.sh (the logout-proof sCMD audit driver).
    helper.py auditors            write prompts/A*.txt from original_workflow.js (auditor prompts, new COMMON block)
    helper.py check FILE KEY      exit 0 if FILE is valid JSON with KEY (or, for .md files, ends with END OF REPORT)
    helper.py merge_prompt        write prompts/merge.txt
    helper.py verify_prompts      write prompts/verify_<id>_<lens>.txt for critical/high/medium findings; print their names
    helper.py combine             write ../VERIFIED.json (findings + verdicts + status) and print the counts
"""
import glob
import json
import os
import re
import sys

D = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(D)
CTX = f"{OUT}/CONTEXT.md"
RULES = (f'Read {CTX} first, including its "Update 2026-12-10" section at the end, and follow its rules (read-only except '
         f'your own new files in {OUT}; no Slurm jobs; login-node analyses under ~5 minutes each; usecols for big CSVs; '
         f'Martin Ying is "he").')

FINDING_FIELDS = ("title, clusters (list), category, severity (critical|high|medium|low|info), claim, evidence, impact, "
                  "fix_or_test, confidence (high|medium|low)")


def common(name):
    prefix = name.split("_")[0]
    return f"""{RULES}
A previous attempt at your audit was cut off by a usage limit before it reported. Its partial work is on disk in {OUT}
(folders and files starting with {prefix}_, plus {prefix}_* scripts and outputs; other auditors' files may help too). Look at
them first and reuse what is sound instead of redoing it; re-check anything you rely on.
Write your detailed working report (tables, exact numbers, file paths with line numbers, literature quotes with table/entry)
to {OUT}/{name}.md. Create that file at the start and append each finding as soon as it is established, so an interruption
loses nothing. Each finding: what is wrong (or verified fine), the evidence, its likely effect on the ages, and the fix or
test. Include "verified OK" items as severity "info" so the report can say what checked out. Do not stop at the first
problem: cover your whole area.
When you are done, write {OUT}/{name}.findings.json, valid JSON of the form
{{"summary": "...", "report_path": "{OUT}/{name}.md", "findings": [{{...}}, ...]}} where each finding has {FINDING_FIELDS};
then append a last line "END OF REPORT" to {OUT}/{name}.md. Your final reply is just the path of the findings file."""


def auditors():
    js = open(f"{D}/original_workflow.js").read()
    for m in re.finditer(r"name: '(A\d_\w+)',\s*prompt: `(.*?)`,\s*\}", js, re.S):
        name, p = m.group(1), m.group(2)
        p = p.replace("${COMMON}", common(name)).replace("${OUT}", OUT).replace("${CTX}", CTX)
        assert "${" not in p, (name, p[p.index("${"):][:40])
        open(f"{D}/prompts/{name}.txt", "w").write(p)
        print(name)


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


def merge_prompt():
    files = sorted(f for f in glob.glob(f"{OUT}/A*.findings.json") if check(f, "findings"))
    missing = [os.path.basename(p)[:-4] for p in sorted(glob.glob(f"{D}/prompts/A*.txt"))
               if not os.path.exists(f"{OUT}/{os.path.basename(p)[:-4]}.findings.json")]
    p = f"""You merge audit findings. {RULES}
Independent auditors of the sCMD 2D-KS cluster-age pipeline wrote their findings to these files (JSON, "findings" lists):
{chr(10).join(files)}
(their detailed reports are the matching .md files).{' Auditors that did not finish: ' + ', '.join(missing) + '.' if missing else ''}
Merge findings that describe the same underlying issue (keep the strongest evidence and the most specific numbers, union the
clusters, severity = the highest given, list every contributing auditor in "sources"). Keep every distinct issue, including
"info" items that record what checked out. Do not invent anything. Assign ids F01, F02, ... ordered by severity (critical
first). Write the result to {OUT}/MERGED.json as valid JSON {{"findings": [...]}}, each finding with id, title, clusters,
category, severity, claim, evidence, impact, fix_or_test, sources. Your final reply is just the path."""
    open(f"{D}/prompts/merge.txt", "w").write(p)


LENSES = {
    "fact": "You are a skeptical fact-checker. Independently re-derive the factual claim from primary sources (the files and "
            "code on disk, the original papers). Try hard to refute it; check numbers, paths, definitions and conventions "
            "yourself. If you cannot check it, answer \"uncertain\".",
    "impact": "You are a skeptical reviewer of impact. Determine whether this issue actually affects the fits as run (which "
              "fits read this value, file or code path?), and estimate its effect on the ages and posteriors, quantitatively "
              "where possible (small login-node computations, existing tests). Say whether it helps explain why NGC 4147, "
              "M55, M30, M15 (W) and NGC 6362 differ from Ying while 47 Tuc and NGC 5466 agree. Try to refute the claimed "
              "impact; \"confirmed\" means the issue is real AND matters as claimed.",
}
LENSES["both"] = LENSES["fact"] + " Then: " + LENSES["impact"][0].lower() + LENSES["impact"][1:]


def verify_prompts():
    f = json.load(open(f"{OUT}/MERGED.json"))["findings"]
    names = []
    for x in f:
        sev = x.get("severity")
        lenses = ["fact", "impact"] if sev in ("critical", "high") else (["both"] if sev == "medium" else [])
        for lens in lenses:
            out = f"{OUT}/verify/{x['id']}_{lens}.json"
            p = f"""{LENSES[lens]}

{RULES} You may write only new files under {OUT}/verify/.

Finding {x['id']}: {json.dumps(x)}

Write your verdict to {out} as valid JSON {{"verdict": "confirmed" | "refuted" | "uncertain", "corrected_claim": "...",
"evidence": "...", "impact_on_ages": "...", "explains_failing_clusters": "..."}}. Your final reply is just the path."""
            n = f"verify_{x['id']}_{lens}"
            open(f"{D}/prompts/{n}.txt", "w").write(p)
            names.append(f"{n}|{out}")
    print("\n".join(names))


def combine():
    f = json.load(open(f"{OUT}/MERGED.json"))["findings"]
    res, counts = [], {}
    for x in f:
        vs = []
        for lens in ("fact", "impact", "both"):
            p = f"{OUT}/verify/{x['id']}_{lens}.json"
            if check(p, "verdict"):
                vs.append({"lens": lens, **json.load(open(p))})
        if x.get("severity") not in ("critical", "high", "medium"):
            st = "unverified-low"
        else:
            conf = sum(v["verdict"] == "confirmed" for v in vs)
            ref = sum(v["verdict"] == "refuted" for v in vs)
            st = ("confirmed" if conf and not ref else "disputed" if conf and ref else "refuted" if ref
                  else "uncertain" if vs else "not-verified")
        counts[st] = counts.get(st, 0) + 1
        res.append({**x, "status": st, "verdicts": vs})
    json.dump({"counts": counts, "findings": res}, open(f"{OUT}/VERIFIED.json", "w"), indent=1)
    print(json.dumps(counts))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "auditors":
        auditors()
    elif cmd == "check":
        sys.exit(0 if check(sys.argv[2], sys.argv[3]) else 1)
    elif cmd == "merge_prompt":
        merge_prompt()
    elif cmd == "verify_prompts":
        verify_prompts()
    elif cmd == "combine":
        combine()
