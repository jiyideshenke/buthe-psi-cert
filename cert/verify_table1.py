"""Machine check of the Lean table ButheCert.ButheTable1 against the published paper.

Source: Jan Buthe, An analytic method for bounding psi(x), Math. Comp. 87 (2018) 1991-2009,
        DOI 10.1090/mcom/3264, arXiv:1511.02032v1, Table 1 (page 13) and Table 2 (page 15).

The raw text extraction of those table pages is shipped as buthe-2018-tables-raw.txt.
This script parses both tables out of that text and compares Table 1 row by row with the
Lean data in ButheCert/ButheTable1.lean.

Result (2026-12-06): 31/31 rows match exactly; the Lean table IS the published Table 1.

Usage:  python3 verify_table1.py
"""
import json
import os
import re
import sys

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, 'buthe-2018-tables-raw.txt')
LEAN = os.path.join(HERE, os.pardir, 'ButheCert', 'ButheTable1.lean')


def parse_table(text):
    out = {}
    pat = re.compile(r'(?:(\d+)\s*×\s*)?10\s+(\d+)\s+(−|-)?\s*\.\s*(\d+)\s*\.\s*(\d+)')
    for m in pat.finditer(text):
        mult = int(m.group(1)) if m.group(1) else 1
        exp = int(m.group(2))
        lo = -int(m.group(4)) if m.group(3) else int(m.group(4))
        out[mult * 10 ** exp] = (lo, int(m.group(5)))
    return out


def main():
    raw = open(RAW, encoding='utf-8').read()
    t1 = parse_table(raw.split('== Page 15 ==')[0])
    t2 = parse_table(raw.split('== Page 15 ==')[1])
    lean = open(LEAN, encoding='utf-8').read()
    rows = [(int(a), int(b), int(c)) for a, b, c in
            re.findall(r'\{ x := (\d+), mLo := (-?\d+), mHi := (-?\d+) \}', lean)]
    mismatch = [(x, (lo, hi), t1.get(x)) for x, lo, hi in rows if t1.get(x) != (lo, hi)]
    extra = sorted(set(t1) - set(x for x, _, _ in rows))
    verdict = 'MATCH' if (not mismatch and not extra and len(rows) == len(t1)) else 'MISMATCH'
    print('published Table 1 rows: %d | Lean rows: %d' % (len(t1), len(rows)))
    print('published Table 2 rows: %d' % len(t2))
    print('mismatches: %s' % (mismatch or 'none'))
    print('published rows missing from the Lean table: %s' % (extra or 'none'))
    print('VERDICT: %s' % verdict)
    json.dump({'table1': {str(k): list(v) for k, v in sorted(t1.items())},
               'table2': {str(k): list(v) for k, v in sorted(t2.items())},
               'lean_rows_checked': len(rows), 'mismatches': mismatch,
               'published_rows_not_in_lean_table': extra, 'verdict': verdict},
              open(os.path.join(HERE, 'buthe_table1_verification.json'), 'w', encoding='utf-8'),
              indent=1, ensure_ascii=False)
    return 0 if verdict == 'MATCH' else 1


if __name__ == '__main__':
    sys.exit(main())
