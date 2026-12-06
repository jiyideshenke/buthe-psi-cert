"""Worst-case error of the Z kernel over the fractional-part p of the remainder.

The kernel error is not a single number: the Hardy-Littlewood correction
R(t) = (-1)^{N-1} u^{-1/4} sum_m C_m(p) u^{-m/2} depends on the fractional
part p = sqrt(u) - N of u = t/(2 pi), and the closed-form table for C_m is
sensitive near p = 1/4 and p = 3/4 (the removable singularities of Psi).

This script samples t = 2 pi (N + p)^2 for a fixed set of p (including the
two singular windows and their neighbourhood), evaluates

    Z = main sum + R(t)

with the dd main sum and a given C table, and compares with mpmath
(dps = 40, rs_zeta for t >= 1e4).  It reports the worst case over p, which
is the number that matters for a Gram scan (one Z evaluation per zero, at
arbitrary p).

Usage:
    python3 kernel_worst_case.py --tables hl_closed_table.json hl_contour_table.json \
                                  --out kernel_worst_case.json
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
import rs_dd_full as RS

TWO_PI = 2.0 * math.pi


def mp_Z(t, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1) / 2, tt)
    if tt >= 10000:
        try:
            z = mp.mp.rs_zeta(s)
        except Exception:
            z = mp.zeta(s)
    else:
        z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
    return float(mp.re(mp.exp(mp.j * th) * z))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", nargs="+", required=True)
    ap.add_argument("--ns", type=int, default=40)
    ap.add_argument("--ps", default="0.0,0.05,0.1,0.2,0.24,0.25,0.26,0.3,0.4,"
                                    "0.5,0.7,0.74,0.75,0.76,0.8,0.9,0.95")
    ap.add_argument("--out", default="kernel_worst_case.json")
    args = ap.parse_args()

    ps = [float(x) for x in args.ps.split(",")]
    tabs = {}
    for path in args.tables:
        t = json.load(open(path, encoding="utf-8"))
        tabs[os.path.basename(path)] = (np.array(t["grid"]), np.array(t["C"]))

    rows = []
    for t0 in (1e4, 1e5, 1e6, 1e7):
        N0 = max(10, int(math.floor(math.sqrt(t0 / TWO_PI))))
        for p in ps:
            N = N0
            t = TWO_PI * (N + p) ** 2
            ref = mp_Z(t)
            row = {"t": t, "p": p, "Z_ref": ref}
            for name in tabs:
                grid, C = tabs[name]
                corr = float(HC.correction(np.array([t]), grid, C)[0])
                z_dd = RS.Z_dd_full(t, corr)
                row[name] = {"corr": corr, "Z_dd": z_dd,
                             "abs_err": abs(z_dd - ref)}
            rows.append(row)
            print("t=%10.4g p=%.3f  " % (t, p)
                  + "  ".join("%s err=%.3e" % (n, rows[-1][n]["abs_err"]) for n in tabs),
                  flush=True)

    out = {"tables": list(tabs.keys()), "rows": rows}
    for name in tabs:
        vals = [r[name]["abs_err"] for r in rows]
        out[name + "_max_abs_err"] = max(vals)
        out[name + "_median_abs_err"] = float(np.median(vals))
        worst = max(rows, key=lambda r: r[name]["abs_err"])
        out[name + "_worst_at"] = {"t": worst["t"], "p": worst["p"],
                                   "abs_err": worst[name]["abs_err"]}
        print("%s: max=%.4e at t=%.4g p=%.3f ; median=%.4e"
              % (name, out[name + "_max_abs_err"], worst["t"], worst["p"],
                 out[name + "_median_abs_err"]))
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print("written", args.out)


if __name__ == "__main__":
    main()
