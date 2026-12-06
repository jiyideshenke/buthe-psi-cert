"""Cross-check the reference used for kernel error measurements.

mpmath's Riemann-Siegel path is not usable as a high-precision reference:
rs_zeta raises "Riemann-Siegel can not compute with such precision" at
40 dps for small t, and for t >= 1e4 its accuracy is capped around 1e-10.
This script therefore compares the mpmath reference against our own
Euler-Maclaurin reference (cert/mp_em.py) at the same points, and reports
the kernel error against both.

Usage: python3 ref_crosscheck.py --out ref_crosscheck.json
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import hl_contour as HC
import mp_em
import rs_dd_full as RS

TWO_PI = 2.0 * math.pi
HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="ref_crosscheck.json")
    ap.add_argument("--dps", type=int, default=40)
    ap.add_argument("--ns", default="10,100")
    args = ap.parse_args()

    tab = json.load(open(os.path.join(HERE, "hl_contour_table.json"), encoding="utf-8"))
    grid = np.array(tab["grid"])
    C = np.array(tab["C"])

    rows = []
    for N in [int(x) for x in args.ns.split(",")]:
        for p in (0.0, 0.25, 0.5, 0.75):
            t = TWO_PI * (N + p) ** 2
            t0 = time.time()
            ref_em = mp_em.Z_em_mp(t, dps=args.dps)
            t_em = time.time() - t0
            try:
                ref_rs = RS.mp_Z(t, dps=args.dps)
            except Exception:
                ref_rs = None
            corr = float(HC.correction(np.array([t]), grid, C)[0])
            kernel = RS.Z_dd_full(t) + corr
            rows.append({"N": N, "p": p, "t": t,
                         "ref_em": float(ref_em),
                         "ref_rs": ref_rs,
                         "ref_rs_minus_em": (abs(ref_rs - float(ref_em))
                                             if ref_rs is not None else None),
                         "kernel": kernel,
                         "kernel_minus_em": abs(kernel - float(ref_em)),
                         "seconds_em": t_em})
            print("N=%4d p=%.2f t=%12.6g  |ref_rs-ref_em|=%s  |kernel-ref_em|=%.3e  (%.1fs)"
                  % (N, p, t,
                     ("%.3e" % rows[-1]["ref_rs_minus_em"])
                     if rows[-1]["ref_rs_minus_em"] is not None else "n/a",
                     rows[-1]["kernel_minus_em"], t_em), flush=True)

    out = {"dps": args.dps, "rows": rows,
           "max_kernel_minus_em": max(r["kernel_minus_em"] for r in rows)}
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
