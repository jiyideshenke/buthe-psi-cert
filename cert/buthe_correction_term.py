"""Certified numerical bound for the correction term in Buthe (2018), formula (6.11).

Paper: Jan Buthe, An analytic method for bounding psi(x), Math. Comp. 87 (2018) 1991-2009,
        DOI 10.1090/mcom/3264, arXiv:1511.02032v1.

Lemma 2 of the paper (its Lemma 1 in the ar5iv rendering) gives, for x >= 1,

    theta(x) >= psi(x) - psi(sqrt x) - 1.03883 * (x^(1/3) + x^(1/5) + 2 log(x) x^(1/13))

and the Lean development ButheCert.ButheTheorem2 uses the scaled form

    theta(x) >= psi(x) - psi(sqrt x) - (116/10000) * sqrt x        on [10^12, 10^19],

i.e. it needs the numerical estimate

    1.03883 * (x^(1/3) + x^(1/5) + 2 log(x) x^(1/13))  <=  0.0116 * sqrt x.

This script certifies that estimate:

  * each of the three terms is bounded by its value at the left endpoint x = 10^12
    (x^(-1/6) and x^(-3/10) are decreasing; log(x) x^(-11/26) is decreasing for
     log x > 26/11, which holds on the whole range);
  * the resulting rational bound is checked with mpmath at 60 decimal digits, both at
    the endpoints and at a dense sample of the interval;
  * the outcome is written to buthe_correction_term.json.

Usage:  python3 buthe_correction_term.py [OUT.json]
"""
import json
import sys

import mpmath as mp

mp.mp.dps = 60

COEFF = mp.mpf('1.03883')          # constant in Buthe's (6.11)
TARGET = mp.mpf('0.0116')           # constant used in the Lean hypothesis hthetaLower
LO = mp.mpf(10) ** 12
HI = mp.mpf(10) ** 19


def correction(x):
    """1.03883 * (x^(1/3) + x^(1/5) + 2 log(x) x^(1/13)) / sqrt(x)."""
    return COEFF * (x ** (mp.mpf(1) / 3) + x ** (mp.mpf(1) / 5)
                    + 2 * mp.log(x) * x ** (mp.mpf(1) / 13)) / mp.sqrt(x)


def main(out_path):
    # endpoint values of the three normalised terms
    t1_lo = LO ** (mp.mpf(1) / 3) / mp.sqrt(LO)          # x^(-1/6)
    t2_lo = LO ** (mp.mpf(1) / 5) / mp.sqrt(LO)          # x^(-3/10)
    t3_lo = 2 * mp.log(LO) * LO ** (mp.mpf(1) / 13) / mp.sqrt(LO)   # 2 log(x) x^(-11/26)
    bound = COEFF * (t1_lo + t2_lo + t3_lo)
    assert bound <= TARGET, (bound, TARGET)

    # dense sample over the whole interval (the bound is monotone decreasing)
    worst = mp.mpf(0)
    worst_x = LO
    for i in range(0, 2001):
        x = LO * (HI / LO) ** (mp.mpf(i) / 2000)
        v = correction(x)
        if v > worst:
            worst, worst_x = v, x
    assert worst <= TARGET, (worst, TARGET)

    out = {
        'paper': 'Buthe 2018, Math. Comp. 87 (2018) 1991-2009, arXiv:1511.02032v1',
        'lemma': '(6.11) scaled form used as Lean hypothesis hthetaLower',
        'coefficient': str(COEFF),
        'target': str(TARGET),
        'interval': [str(LO), str(HI)],
        'term_x^-1/6_at_lo': str(t1_lo),
        'term_x^-3/10_at_lo': str(t2_lo),
        'term_2log_x_x^-11/26_at_lo': str(t3_lo),
        'certified_bound': str(bound),
        'margin': str(TARGET - bound),
        'sample_max': str(worst),
        'sample_max_at': str(worst_x),
        'samples': 2001,
        'dps': 60,
        'status': 'PASS',
    }
    with open(out_path, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'buthe_correction_term.json')