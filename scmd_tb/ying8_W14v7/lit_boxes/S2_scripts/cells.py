"""Automatic display cells from the L-agent strings (imported by build_rows.py)."""
import re
PROT = [(r'\(m-M\)', '<mM>'), (r'E\(([A-Za-z0-9]+)-([A-Za-z0-9]+)\)', r'<E:\1:\2>')]


def clean(s):
    if s is None:
        return ''
    s = str(s)
    for p, r in PROT:
        s = re.sub(p, r, s)
    for _ in range(2):
        s = re.sub(r'\([^()]*\)', '', s)
    s = s.split(';')[0]
    s = s.replace('<mM>', '(m-M)')
    s = re.sub(r'<E:([^:]+):([^>]+)>', r'E(\1-\2)', s)
    s = s.replace('+-', '±').replace('+/-', '±')
    s = re.sub(r'±(\d)', r'± \1', s)
    s = re.sub(r'(\d)±', r'\1 ±', s)
    return re.sub(r'\s+', ' ', s).strip(' ,')


def meth(s):
    s = clean(s)
    s = re.split(r'[,;]', s)[0]
    return s[:48]
