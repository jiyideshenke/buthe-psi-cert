"""Where does the remaining Z-kernel error come from?

At t ~ 6.3e4 (u = t/2pi = 1e4) the dd kernel with the contour table still
shows an error of ~4.4e-10 over p.  Two candidates:

  (a) the double-double main sum  2 sum_{n<=N} n^{-1/2} cos(theta(t) - t log n),
  (b) the truncation of the Hardy-Littlewood series after C_3 (the next term
      is C_4(p) u^{-2}, and the C_m grow quickly).

This script separates them: the exact remainder is recovered from the mpmath
reference, R_exact = Z_ref - main_sum_float64, and compared with the
tabulated correction.

Usage: python3 hl_truncation_probe.py --out hl_truncation.json
"""

import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import hl_closed_form as OLD
import hl_contour as HC
import rs_dd_full as RS

TWO_PI = 2.0 * math.pi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="hl_truncation.json")
    ap.add_argument("--ps", default="0.0,0.25,0.5,0.75")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    old_tab = json.load(open(os.path.join(here, "hl_closed_table.json"), encoding="utf-8"))
    old_grid = np.array(old_tab["grid"])
    old_C = np.array(old_tab["C"])
    new_tab = json.load(open(os.path.join(here, "hl_contour_table.json"), encoding="utf-8"))
    new_grid = np.array(new_tab["grid"])
    new_C = np.array(new_tab["C"])

    rows = []
    for N in (10, 100, 1000):
        for p in [float(x) for x in args.ps.split(",")]:
            t = TWO_PI * (N + p) ** 2
            ref = RS.mp_Z(t)
            main_ff = float(OLD.main_sum(np.array([t]))[0])
            main_dd = RS.Z_dd_full(t)
            r_exact = ref - main_ff
            c_old = float(HC.correction(np.array([t]), old_grid, old_C)[0])
            c_new = float(HC.correction(np.array([t]), new_grid, new_C)[0])
            rows.append({"N": N, "p": p, "t": t, "u": t / TWO_PI,
                         "Z_ref": ref,
                         "main_dd": main_dd, "main_ff": main_ff,
                         "main_err_dd": abs(main_dd - main_ff),
                         "R_exact": r_exact,
                         "corr_old": c_old, "corr_new": c_new,
                         "corr_err_old": abs(c_old - r_exact),
                         "corr_err_new": abs(c_new - r_exact),
                         "total_err_old": abs(main_dd + c_old - ref),
                         "total_err_new": abs(main_dd + c_new - ref)})
            print("N=%5d p=%.2f t=%12.6g | main_err_dd=%.3e  corr_err_old=%.3e "
                  "corr_err_new=%.3e  total_old=%.3e  total_new=%.3e"
                  % (N, p, t, rows[-1]["main_err_dd"], rows[-1]["corr_err_old"],
                     rows[-1]["corr_err_new"], rows[-1]["total_err_old"],
                     rows[-1]["total_err_new"]), flush=True)

    out = {"rows": rows}
    for key in ("main_err_dd", "corr_err_old", "corr_err_new",
                "total_err_old", "total_err_new"):
        out["max_" + key] = max(r[key] for r in rows)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
