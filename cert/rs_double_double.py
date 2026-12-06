"""Double-double (about 32 digit) evaluation of the Riemann-Siegel main sum.

Why
---
At t = 1e11 the phase theta(t) - t*log(n) has magnitude ~1e12, and float64
resolves that to ~2.4e-4 rad.  Measured (cert/gpu_rs_kernel.json): the
float64 round-off floor of Z(t) is 2.8e-7 at t = 1e8 and is the dominant error
once the Hardy-Littlewood table is accurate.  Double-double arithmetic removes
that floor: every quantity below is carried as a pair (hi, lo) of float64.

What is computed
---------------
    Z(t) = 2 * sum_{n=1}^{N} n^{-1/2} * cos(phi(t,n)) + (correction)
    phi(t,n) = (t/2)*log(t/(2 pi n^2)) - t/2 - pi/8 + 1/(48 t) + 7/(5760 t^3)

The identity theta(t) - t*log(n) = (t/2)*log(t/(2 pi n^2)) - t/2 - pi/8 + ...
keeps the logarithm argument of order one (so its own rounding is benign) and
moves the only large cancellation into a double-double product.

The cosine is evaluated as cos(hi+lo) = cos(hi)*cos(lo) - sin(hi)*sin(lo), so the
correction lo is applied exactly; the residual limit is then the float64
accuracy of libm cos/sin (about 1e-16 per term).

Usage:  python3 rs_double_double.py --out rs_double_double.json
"""

import argparse
import json
import math

import numpy as np

TWO_PI = 2.0 * math.pi
PI_HI = 3.14159265358979311600e+00
PI_LO = 1.22464679914735320717e-16


def two_sum(a, b):
    s = a + b
    bb = s - a
    err = (a - (s - bb)) + (b - bb)
    return s, err


def two_prod(a, b):
    p = a * b
    SPLIT = 134217729.0            # 2^27 + 1
    ca = SPLIT * a
    a_hi = ca - (ca - a)
    a_lo = a - a_hi
    cb = SPLIT * b
    b_hi = cb - (cb - b)
    b_lo = b - b_hi
    err = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo
    return p, err


def dd_add(ah, al, bh, bl):
    s, e = two_sum(ah, bh)
    e = e + al + bl
    s2, e2 = two_sum(s, e)
    return s2, e2


def dd_mul(ah, al, bh, bl):
    p, e = two_prod(ah, bh)
    e = e + (ah * bl + al * bh)
    s, e2 = two_sum(p, e)
    return s, e2


def dd_mul_scalar(ah, al, c):
    p, e = two_prod(ah, c)
    e = e + al * c
    s, e2 = two_sum(p, e)
    return s, e2


def dd_sub(ah, al, bh, bl):
    return dd_add(ah, al, -bh, -bl)


LOG2_HI = 6.93147180559945286227e-01
LOG2_LO = 2.31904681384629955842e-17


def dd_log(xh, xl):
    """log(xh + xl) as a double-double pair (about 32 digits).

    The naive float64 log has a 1-ulp error which the phase multiplies
    by t/2, so it must be computed in double-double throughout:
      x = m * 2^k with m in [1/sqrt2, sqrt2)  (exact scaling)
      log(m) = 2*atanh(y),  y = (m-1)/(m+1), |y| <= 0.1716
      log(x) = log(m) + k*log(2)
    """
    m, k = np.frexp(xh)
    small = m < 0.70710678118654752440
    m2 = np.where(small, m * 2.0, m)
    kk = (k - small.astype(np.int64)).astype(np.float64)
    # y = (m2 - 1) / (m2 + 1) in double-double
    num_h, num_l = two_sum(m2, -1.0)
    den_h, den_l = two_sum(m2, 1.0)
    y_h, y_l = dd_div(num_h, num_l, den_h, den_l)
    y2_h, y2_l = dd_mul(y_h, y_l, y_h, y_l)
    # log(m) = 2 * sum_{j>=0} y^(2j+1)/(2j+1), accumulated in dd
    term_h, term_l = y_h.copy(), y_l.copy()
    acc_h, acc_l = y_h.copy(), y_l.copy()
    for j in range(1, 80):
        term_h, term_l = dd_mul(term_h, term_l, y2_h, y2_l)
        # divide by (2j+1) in double-double: the float64 reciprocal alone
        # would leave a 1e-17 relative error in every term
        add_h, add_l = dd_div(term_h, term_l, float(2 * j + 1), 0.0)
        acc_h, acc_l = dd_add(acc_h, acc_l, add_h, add_l)
        if np.all(np.abs(add_h) < 1e-36 * np.abs(acc_h)):
            break
    logm_h, logm_l = dd_mul_scalar(acc_h, acc_l, 2.0)
    # + k*log(2)
    kl_h, kl_l = dd_mul_scalar(LOG2_HI, LOG2_LO, kk)
    out_h, out_l = dd_add(logm_h, logm_l, kl_h, kl_l)
    # + log1p(xl/xh): the low word of the input
    corr_h, corr_l = dd_div(xl, 0.0 + np.zeros_like(xh), xh, np.zeros_like(xh))
    out_h, out_l = dd_add(out_h, out_l, corr_h, corr_l)
    return out_h, out_l


def dd_div(ah, al, bh, bl):
    q1 = ah / bh
    # residual r = (a - q1*b) / b, with the low word of b included
    p, e = two_prod(q1, bh)
    num, nume = dd_sub(ah, al, p, e)
    qb_h, qb_l = dd_mul(q1, 0.0, bl, 0.0)
    num, nume = dd_sub(num, nume, qb_h, qb_l)
    r = num / bh
    q2 = r + nume / bh
    return dd_add(q1, 0.0, q2, 0.0)


def theta_phase(t, n):
    """Double-double phase phi(t,n) for arrays t (scalar) and n (array)."""
    # L = log(t) - log(2 pi) - 2 log(n), all in double-double
    lt_h, lt_l = dd_log(np.array(float(t)), np.array(0.0))
    two_pi_h, two_pi_l = dd_mul(PI_HI, PI_LO, 2.0, 0.0)
    lp_h, lp_l = dd_log(two_pi_h, two_pi_l)
    ln_h, ln_l = dd_log(n.astype(np.float64), np.zeros_like(n))
    l_h, l_l = dd_sub(lt_h, lt_l, lp_h, lp_l)
    two_ln_h, two_ln_l = dd_mul_scalar(ln_h, ln_l, 2.0)
    L_h, L_l = dd_sub(l_h, l_l, two_ln_h, two_ln_l)
    # phi = (t/2)*L - t/2 - pi/8 + 1/(48 t) + 7/(5760 t^3)
    half_t = 0.5 * float(t)
    p_h, p_l = dd_mul_scalar(L_h, L_l, half_t)
    p_h, p_l = dd_add(p_h, p_l, -half_t, 0.0)
    p_h, p_l = dd_add(p_h, p_l, -PI_HI / 8.0, -PI_LO / 8.0)
    inv = 1.0 / (48.0 * float(t))
    p_h, p_l = dd_add(p_h, p_l, inv, 0.0)
    inv3 = 7.0 / (5760.0 * float(t) ** 3)
    p_h, p_l = dd_add(p_h, p_l, inv3, 0.0)
    return p_h, p_l


def Z_dd(t, correction=None):
    """Z(t) with a double-double phase (float64 accumulation, Neumaier)."""
    N = int(math.floor(math.sqrt(float(t) / TWO_PI)))
    n = np.arange(1, N + 1, dtype=np.float64)
    ph_hi, ph_lo = theta_phase(t, n)
    c_hi = np.cos(ph_hi)
    s_hi = np.sin(ph_hi)
    # cos(hi+lo) = cos(hi) cos(lo) - sin(hi) sin(lo),  cos(lo) ~ 1 - lo^2/2
    cos_lo = 1.0 - 0.5 * ph_lo * ph_lo
    sin_lo = ph_lo
    terms = (n ** -0.5) * (c_hi * cos_lo - s_hi * sin_lo)
    # Neumaier compensated summation
    s = 0.0
    c = 0.0
    for v in terms:
        tt = s + v
        if abs(s) >= abs(v):
            c += (s - tt) + v
        else:
            c += (v - tt) + s
        s = tt
    z = 2.0 * (s + c)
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
    return mp.re(mp.exp(mp.j * th) * z)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="rs_double_double.json")
    ap.add_argument("--ts", default="10000,100000,1000000,10000000,100000000,1000000000")
    args = ap.parse_args()
    ts = [float(x) for x in args.ts.split(",")]
    out = {"module": "rs_double_double", "note": "double-double phase, float64 cos, Neumaier sum"}
    rows = []
    for t in ts:
        t0 = __import__("time").time()
        z = Z_dd(t)
        el = __import__("time").time() - t0
        ref = float(mp_Z(t))
        err = abs(z - ref)
        rows.append({"t": t, "N": int(math.floor(math.sqrt(t / TWO_PI))),
                     "Z_dd": z, "Z_ref": ref, "abs_err": err,
                     "seconds": el})
        print("%14.4g  N=%8d  err=%.6e  (%.2fs)" % (t, rows[-1]["N"], err, el), flush=True)
    out["rows"] = rows
    out["max_abs_err"] = max(r["abs_err"] for r in rows)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print("max_abs_err =", out["max_abs_err"])


if __name__ == "__main__":
    main()
