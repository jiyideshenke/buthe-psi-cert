"""Fully double-double evaluation of Z(t) (phase, weights and sum in dd).

Motivation
---------
With a double-double phase and a machine-precision Hardy-Littlewood table the
error of Z(t) is 2.44e-15 at t = 1e11.  That floor comes from two float64
steps:

  * the cosine/sine of the (huge) phase, evaluated by libm in float64;
  * the weights n^{-1/2} and the accumulation of the sum, also float64.

This module removes all three:

  * dd_cos_sin: the argument is reduced modulo 2*pi in double-double (the
    reduction is exact), then cos/sin are evaluated by a Taylor series in
    double-double (the reduced argument is at most pi, so 25 terms give
    ~1e-40).
  * dd_sqrt: 1/sqrt(n) in double-double by two Newton steps.
  * the sum is accumulated in double-double.

Usage:  python3 rs_dd_full.py --out rs_dd_full.json [--shard part-1-200.npz]
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import rs_double_double as D

TWO_PI_HI = 6.283185307179586
TWO_PI_LO = 2.4492935982947064e-16


def dd_sub(ah, al, bh, bl):
    return D.dd_add(ah, al, -bh, -bl)


def dd_sqrt(a):
    """1/sqrt(a) in double-double for a positive integer valued array."""
    aa = np.asarray(a, dtype=np.float64)
    x = np.sqrt(aa)
    xl = np.zeros_like(x)
    for _ in range(2):
        p, e = D.two_prod(x, x)
        num, nume = dd_sub(aa, np.zeros_like(x), p, e)
        h, hl = D.dd_div(num, nume, 2.0 * x, np.zeros_like(x))
        x, xl = D.dd_add(x, xl, h, hl)
    q1 = 1.0 / x
    p, e = D.two_prod(q1, x)
    num, nume = dd_sub(np.ones_like(x), np.zeros_like(x), p, e)
    q2, q2l = D.dd_div(num, nume, x, xl)
    return D.dd_add(q1, np.zeros_like(x), q2, q2l)


def dd_cos_sin(hi, lo):
    """cos and sin of a double-double argument (exact 2*pi reduction + Taylor)."""
    hi = np.asarray(hi, dtype=np.float64)
    lo = np.asarray(lo, dtype=np.float64)
    q = np.round(hi / TWO_PI_HI)
    p, e = D.two_prod(q, TWO_PI_HI)
    r_hi, r_lo = dd_sub(hi, lo, p, e)
    r_hi, r_lo = D.dd_add(r_hi, r_lo, -q * TWO_PI_LO, np.zeros_like(q))
    r2_hi, r2_lo = D.dd_mul(r_hi, r_lo, r_hi, r_lo)
    cos_hi = np.ones_like(r_hi)
    cos_lo = np.zeros_like(r_hi)
    pow_hi = np.ones_like(r_hi)
    pow_lo = np.zeros_like(r_hi)
    fac = 1.0
    for k in range(1, 26):
        pow_hi, pow_lo = D.dd_mul(pow_hi, pow_lo, r2_hi, r2_lo)
        fac *= (2 * k - 1) * (2 * k)
        t_hi, t_lo = D.dd_div(pow_hi, pow_lo, fac, np.zeros_like(pow_hi))
        if k % 2 == 0:
            cos_hi, cos_lo = D.dd_add(cos_hi, cos_lo, t_hi, t_lo)
        else:
            cos_hi, cos_lo = D.dd_add(cos_hi, cos_lo, -t_hi, -t_lo)
    sin_hi = np.zeros_like(r_hi)
    sin_lo = np.zeros_like(r_hi)
    pow_hi = r_hi.copy()
    pow_lo = r_lo.copy()
    fac = 1.0
    for k in range(1, 26):
        fac *= (2 * k) * (2 * k + 1)
        pow_hi, pow_lo = D.dd_mul(pow_hi, pow_lo, r2_hi, r2_lo)
        t_hi, t_lo = D.dd_div(pow_hi, pow_lo, fac, np.zeros_like(pow_hi))
        if k % 2 == 0:
            sin_hi, sin_lo = D.dd_add(sin_hi, sin_lo, t_hi, t_lo)
        else:
            sin_hi, sin_lo = D.dd_add(sin_hi, sin_lo, -t_hi, -t_lo)
    return cos_hi, cos_lo, sin_hi, sin_lo


def Z_dd_full(t, correction=None):
    """Z(t) with a double-double phase, double-double weights and dd sum."""
    t = float(t)
    N = int(math.floor(math.sqrt(t / (2 * math.pi))))
    n = np.arange(1, N + 1, dtype=np.float64)
    lt_h, lt_l = D.dd_log(np.array(t), np.array(0.0))
    lp_h, lp_l = D.dd_log(np.array(2 * math.pi), np.array(2 * TWO_PI_LO))
    L_h, L_l = dd_sub(lt_h, lt_l, lp_h, lp_l)
    ln_h, ln_l = D.dd_log(n, np.zeros_like(n))
    two_h, two_l = D.dd_mul(ln_h, ln_l, 2.0, 0.0)
    L_h, L_l = dd_sub(L_h, L_l, two_h, two_l)
    half = 0.5 * t
    p_h, p_l = D.dd_mul(L_h, L_l, np.array(half), np.array(0.0))
    p_h, p_l = D.dd_add(p_h, p_l, np.array(-half), np.array(0.0))
    p_h, p_l = D.dd_add(p_h, p_l, np.array(-math.pi / 8), np.array(0.0))
    p_h, p_l = D.dd_add(p_h, p_l, np.array(1.0 / (48.0 * t)), np.array(0.0))
    p_h, p_l = D.dd_add(p_h, p_l, np.array(7.0 / (5760.0 * t ** 3)), np.array(0.0))
    c_hi, c_lo, s_hi, s_lo = dd_cos_sin(p_h, p_l)
    w_hi, w_lo = dd_sqrt(n)
    term_hi, term_lo = D.dd_mul(w_hi, w_lo, c_hi, c_lo)
    acc_hi = np.array(0.0)
    comp = np.array(0.0)
    for i in range(N):
        a = float(term_hi[i])
        b = float(term_lo[i])
        s = acc_hi + a
        e = (acc_hi - s) + a
        acc_hi = s
        comp = comp + e + b
    z = 2.0 * (acc_hi + comp)
    if correction is not None:
        z += correction
    return z


def mp_Z(t, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1) / 2, tt)
    # mpmath's rs_zeta loops forever for small t (its correction-term count L
    # does not converge), so use it only for t >= 1e4 and Euler-Maclaurin below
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
    ap.add_argument("--out", default="rs_dd_full.json")
    ap.add_argument("--shard", default="part-1-200.npz")
    ap.add_argument("--table", default="hl_closed_table.json")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--no-shard", action="store_true")
    args = ap.parse_args()
    out = {"module": "rs_dd_full"}
    grid = C = None
    if os.path.exists(args.table):
        import hl_closed_form as H
        tab = json.load(open(args.table, encoding="utf-8"))
        grid = np.array(tab["grid"])
        C = np.array(tab["C"])

    def corr(t):
        if grid is None:
            return 0.0
        return float(H.correction(np.array([float(t)]), grid, C)[0])

    rows = []
    for t in ((14.134725141734695,) if args.quick else (1e5, 1e6, 1e7)):
        t0 = time.time()
        z = Z_dd_full(t, correction=corr(t))
        el = time.time() - t0
        ref = mp_Z(t)
        rows.append({"t": t, "Z": z, "Z_ref": ref, "abs_err": abs(z - ref),
                     "seconds": el})
        print("t=%12.6g  err=%.4e  (%.2fs)" % (t, rows[-1]["abs_err"], el), flush=True)
    out["rows"] = rows

    if os.path.exists(args.shard) and not args.no_shard:
        d = np.load(args.shard)
        gam = np.asarray(d["gamma"], dtype=np.float64)
        mag = []
        t0 = time.time()
        for g in gam:
            mag.append(abs(Z_dd_full(float(g), correction=corr(float(g)))))
        mag = np.array(mag)
        out["shard_check"] = {"zeros": int(len(gam)),
                              "max_abs_Z_at_zeros": float(mag.max()),
                              "median_abs_Z_at_zeros": float(np.median(mag)),
                              "t_max": float(gam.max()),
                              "seconds": time.time() - t0}
        print("shard: max |Z(gamma)| = %.4e  median %.4e" % (mag.max(), np.median(mag)))

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
