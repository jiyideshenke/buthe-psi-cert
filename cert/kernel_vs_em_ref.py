"""Kernel error against an independent Euler-Maclaurin reference.

For each height t = 2 pi (N+p)^2 we compare

  kernel_old  = dd main sum + correction from the masked table,
  kernel_new  = dd main sum + correction from the contour table,
  ref_em      = our Euler-Maclaurin reference at 40 dps (cert/mp_em.py),
  ref_rs      = mpmath's Riemann-Siegel value (limited precision),

so that the error of the kernel is measured against a reference whose own
error is far below the effect being measured.

Usage: python3 kernel_vs_em_ref.py --out kernel_vs_em_ref.json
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
    ap.add_argument("--out", default="kernel_vs_em_ref.json")
    ap.add_argument("--dps", type=int, default=40)
    ap.add_argument("--ns", default="10,100,1000")
    ap.add_argument("--ps", default="0.0,0.25,0.5,0.75")
    args = ap.parse_args()

    old = json.load(open(os.path.join(HERE, "hl_closed_table.json"), encoding="utf-8"))
    og = np.array(old["grid"])
    oC = np.array(old["C"])
    new = json.load(open(os.path.join(HERE, "hl_contour_table.json"), encoding="utf-8"))
    ng = np.array(new["grid"])
    nC = np.array(new["C"])

    rows = []
    for N in [int(x) for x in args.ns.split(",")]:
        for p in [float(x) for x in args.ps.split(",")]:
            t = TWO_PI * (N + p) ** 2
            t0 = time.time()
            ref_em = mp_em.Z_em_mp(t, dps=args.dps)
            t_em = time.time() - t0
            try:
                ref_rs = RS.mp_Z(t, dps=args.dps)
            except Exception:
                ref_rs = float("nan")
            main_dd = RS.Z_dd_full(t)
            c_old = float(HC.correction(np.array([t]), og, oC)[0])
            c_new = float(HC.correction(np.array([t]), ng, nC)[0])
            row = {"N": N, "p": p, "t": t, "u": t / TWO_PI,
                   "ref_em": mp_em.mp.nstr(ref_em, 25) if hasattr(mp_em, "mp") else str(ref_em),
                   "ref_em_float": float(ref_em),
                   "ref_rs": ref_rs,
                   "ref_rs_minus_em": abs(ref_rs - float(ref_em)) if ref_rs == ref_rs else None,
                   "kernel_old": main_dd + c_old,
                   "kernel_new": main_dd + c_new,
                   "err_old_vs_em": abs(main_dd + c_old - float(ref_em)),
                   "err_new_vs_em": abs(main_dd + c_new - float(ref_em)),
                   "seconds_em": t_em}
            rows.append(row)
            print("N=%5d p=%.2f t=%12.6g | ref_rs-ref_em=%.3e  err_old=%.3e  "
                  "err_new=%.3e  (em %.1fs)"
                  % (N, p, t, row["ref_rs_minus_em"] or -1, row["err_old_vs_em"],
                     row["err_new_vs_em"], t_em), flush=True)

    out = {"dps": args.dps, "rows": rows,
           "max_err_old_vs_em": max(r["err_old_vs_em"] for r in rows),
           "max_err_new_vs_em": max(r["err_new_vs_em"] for r in rows),
           "max_ref_rs_minus_em": max((r["ref_rs_minus_em"] or 0.0) for r in rows)}
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
