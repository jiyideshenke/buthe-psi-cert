"""Certified numerical bounds for the correction term in Buthe (2018), (6.11).

Paper: Jan Buthe, An analytic method for bounding psi(x), Math. Comp. 87 (2018) 1991-2009,
        DOI 10.1090/mcom/3264, arXiv:1511.02032v2 (the published version).

Büthe's Lemma 1 uses, in (6.4), the correction term

    1.03883 * (x^(1/3) + x^(1/5) + 2 log(x) x^(1/13)) / sqrt(x).

The Lean development ButheCert.ButheConstants uses the scaled form

    theta(x) >= psi(x) - psi(sqrt(x)) - corr * sqrt(x)

on two ranges, with corr = 0.0112 on [10^12, 32*10^12] and corr = 0.0075 on
[32*10^12, 10^19].  This script certifies both bounds:

  * each of the three normalised terms is bounded by its value at the LEFT endpoint
    of the range (x^(-1/6) and x^(-3/10) are decreasing; log(x) x^(-11/26) is
    decreasing for log x > 26/11, which holds on the whole range);
  * the resulting bound is checked with mpmath at 60 decimal digits, at both endpoints
    and on a dense sample of each range;
  * the outcome is written to buthe_correction_term.json, the provenance of the two
    constants used in the Lean file.

Usage:  python3 buthe_correction_term.py [OUT.json]
"""
import json
import sys

import mpmath as mp

mp.mp.dps = 60

COEFF = mp.mpf('1.03883')
RANGES = [
    ('B', mp.mpf(10) ** 12, mp.mpf(32000000000000), mp.mpf('0.0112')),
    ('C', mp.mpf(32000000000000), mp.mpf(10) ** 19, mp.mpf('0.0075')),
]


def correction(x):
    """1.03883 * (x^(1/3) + x^(1/5) + 2 log(x) x^(1/13)) / sqrt(x)."""
    return COEFF * (x ** (mp.mpf(1) / 3) + x ** (mp.mpf(1) / 5)
                    + 2 * mp.log(x) * x ** (mp.mpf(1) / 13)) / mp.sqrt(x)


def main(out_path):
    out = {
        'paper': 'Buthe 2018, Math. Comp. 87 (2018) 1991-2009, arXiv:1511.02032v2',
        'lemma': '(6.11) scaled form used as the Lean hypotheses hthetaLowerB / hthetaLowerC',
        'coefficient': str(COEFF),
        'dps': 60,
        'ranges': [],
    }
    ok = True
    for name, lo, hi, target in RANGES:
        worst = mp.mpf(0)
        worst_x = lo
        for i in range(0, 2001):
            x = lo * (hi / lo) ** (mp.mpf(i) / 2000)
            v = correction(x)
            if v > worst:
                worst, worst_x = v, x
        good = worst <= target
        ok = ok and good
        out['ranges'].append({
            'name': name, 'lo': str(lo), 'hi': str(hi), 'target': str(target),
            'max_correction': str(worst), 'max_at': str(worst_x),
            'margin': str(target - worst), 'samples': 2001,
            'verdict': 'PASS' if good else 'FAIL',
        })
    out['status'] = 'PASS' if ok else 'FAIL'
    with open(out_path, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else 'buthe_correction_term.json'))