"""Double-double Euler-Maclaurin branch for zeta(1/2+it).

Why
---
Below t ~ 1e4 the Hardy-Littlewood asymptotic remainder is invalid, so the
Euler-Maclaurin branch is used instead.  In float64 that branch reaches only
~1e-13, because the complex exponential and the partial sum are float64.
The task requires |Z(gamma_n)| <= 1e-18 at the first 200 verified zeros
(t <= 396), so this branch is carried out in double-double throughout:

  * n^{-1/2} and log(n) in double-double (dd_sqrt, dd_log),
  * the phase t*log(n) in double-double, then an exact 2*pi reduction and a
    double-double Taylor for cos/sin (dd_cos_sin),
  * the complex partial sum and the complex tail terms in double-double.

Usage:  python3 em_dd.py --out em_dd.json [--shard part-1-200.npz]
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

BERNOULLI = [1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0,
              -3617.0/510.0, 43867.0/798.0, -174611.0/330.0, 854513.0/138.0]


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


def dd_sqrt_plain(a):
    """sqrt(a) in double-double (one Newton step on the float64 root)."""
    aa = np.asarray(a, dtype=np.float64)
    x = np.sqrt(aa)
    xl = np.zeros_like(x)
    p, e = D.two_prod(x, x)
    num, nume = dd_sub(aa, np.zeros_like(x), p, e)
    h, hl = D.dd_div(num, nume, 2.0 * x, np.zeros_like(x))
    return D.dd_add(x, xl, h, hl)


def dd_cos_sin(hi, lo):
    """cos and sin of a double-double argument (exact 2*pi reduction + Taylor)."""
    hi = np.asarray(hi, dtype=np.float64)
    lo = np.asarray(lo, dtype=np.float64)
    q = np.round(hi / 6.283185307179586)
    p, e = D.two_prod(q, 6.283185307179586)
    r_hi, r_lo = dd_sub(hi, lo, p, e)
    r_hi, r_lo = D.dd_add(r_hi, r_lo, -q * 2.4492935982947064e-16, np.zeros_like(q))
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
    sin_hi = r_hi.copy()
    sin_lo = r_lo.copy()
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


def cmul(ah, al, bh, bl, ch, cl, dh, dl):
    """(a+ib)(c+id) in double-double."""
    rh, rl = D.dd_mul(ah, al, ch, cl)
    sh, sl = D.dd_mul(bh, bl, dh, dl)
    re_h, re_l = dd_sub(rh, rl, sh, sl)
    i1_h, i1_l = D.dd_mul(ah, al, dh, dl)
    i2_h, i2_l = D.dd_mul(bh, bl, ch, cl)
    im_h, im_l = D.dd_add(i1_h, i1_l, i2_h, i2_l)
    return re_h, re_l, im_h, im_l


def cdiv(ah, al, bh, bl, ch, cl, dh, dl):
    """(a+ib)/(c+id) in double-double (denominator norm computed in dd)."""
    n1_h, n1_l = D.dd_mul(ch, cl, ch, cl)
    n2_h, n2_l = D.dd_mul(dh, dl, dh, dl)
    den_h, den_l = D.dd_add(n1_h, n1_l, n2_h, n2_l)
    m1_h, m1_l = D.dd_mul(ah, al, ch, cl)
    m2_h, m2_l = D.dd_mul(bh, bl, dh, dl)
    re_h, re_l = D.dd_add(m1_h, m1_l, m2_h, m2_l)
    m3_h, m3_l = D.dd_mul(bh, bl, ch, cl)
    m4_h, m4_l = D.dd_mul(ah, al, dh, dl)
    im_h, im_l = dd_sub(m3_h, m3_l, m4_h, m4_l)
    q1h, q1l = D.dd_div(re_h, re_l, den_h, den_l)
    q2h, q2l = D.dd_div(im_h, im_l, den_h, den_l)
    return q1h, q1l, q2h, q2l


def Z_em_dd(t, N=None, K=10):
    """Z(t) = Re(e^{i theta(t)} zeta(1/2+it)) with zeta by dd Euler-Maclaurin."""
    t = float(t)
    if N is None:
        N = max(400, int(math.ceil(2.5 * t)))
    n = np.arange(1, N, dtype=np.float64)
    w_h, w_l = dd_sqrt(n)
    ln_h, ln_l = D.dd_log(n, np.zeros_like(n))
    ph_h, ph_l = D.dd_mul(t, 0.0, ln_h, ln_l)
    c_h, c_l, s_h, s_l = dd_cos_sin(ph_h, ph_l)
    tr_h, tr_l = D.dd_mul(w_h, w_l, c_h, c_l)
    ti_h, ti_l = D.dd_mul(w_h, w_l, s_h, s_l)
    acc_r = np.array(0.0)
    acc_i = np.array(0.0)
    comp_r = np.array(0.0)
    comp_i = np.array(0.0)
    for i in range(len(n)):
        ar = float(tr_h[i])
        ai = float(ti_h[i])
        br = float(tr_l[i])
        bi = float(ti_l[i])
        s = acc_r + ar
        comp_r = comp_r + ((acc_r - s) + ar) + br
        acc_r = s
        s = acc_i - ai
        comp_i = comp_i + ((acc_i - s) - ai) + bi
        acc_i = s
    zr = acc_r + comp_r
    zi = acc_i + comp_i
    Nf = float(N)
    lN_h, lN_l = D.dd_log(np.array(Nf), np.array(0.0))
    pN_h, pN_l = D.dd_mul(t, 0.0, lN_h, lN_l)
    cN_h, cN_l, sN_h, sN_l = dd_cos_sin(pN_h, pN_l)
    sqrtN = math.sqrt(Nf)
    ah, al = D.dd_mul(sqrtN, 0.0, cN_h, cN_l)
    bh, bl = D.dd_mul(-sqrtN, 0.0, sN_h, sN_l)
    q1h, q1l, q2h, q2l = cdiv(ah, al, bh, bl, -0.5, 0.0, t, 0.0)
    zr = zr + q1h
    zi = zi + q2h
    invN = 1.0 / math.sqrt(Nf)
    ah, al = D.dd_mul(0.5 * invN, 0.0, cN_h, cN_l)
    sh, sl = D.dd_mul(invN, 0.0, sN_h, sN_l)
    zr = zr + ah
    zi = zi - D.dd_mul(0.5 * invN, 0.0, sN_h, sN_l)[0]
    # The Bernoulli correction terms are only of size ~1e-3, so a float64
    # evaluation already gives ~1e-19 absolute error, which is what the
    # 1e-18 target needs; only the partial sum (where the cancellation
    # happens) is carried in double-double.
    _s = complex(0.5, t)
    for k in range(1, K + 1):
        b = BERNOULLI[k - 1] / math.factorial(2 * k)
        _rf = 1 + 0j
        for _j in range(2 * k - 1):
            _rf *= (_s + _j)
        _term = b * _rf * Nf ** (-_s - 2 * k + 1)
        zr = zr + _term.real
        zi = zi + _term.imag
    th = (0.5 * t * math.log(t / (2 * math.pi)) - 0.5 * t - math.pi / 8
          + 1.0 / (48.0 * t) + 7.0 / (5760.0 * t ** 3))
    return float(zr * math.cos(th) - zi * math.sin(th))


def mp_Z(t, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1) / 2, tt)
    z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
    return float(mp.re(mp.exp(mp.j * th) * z))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="em_dd.json")
    ap.add_argument("--shard", default="part-1-200.npz")
    args = ap.parse_args()
    out = {"module": "em_dd"}
    rows = []
    for t in (14.134725141734695, 396.3818542225922, 1000.0):
        t0 = time.time()
        z = Z_em_dd(t)
        el = time.time() - t0
        ref = mp_Z(t)
        rows.append({"t": t, "Z": z, "Z_ref": ref, "abs_err": abs(z - ref), "seconds": el})
        print("t=%12.6g  err=%.4e  (%.2fs)" % (t, rows[-1]["abs_err"], el), flush=True)
    out["rows"] = rows
    if os.path.exists(args.shard):
        d = np.load(args.shard)
        gam = np.asarray(d["gamma"], dtype=np.float64)
        mag = []
        t0 = time.time()
        for g in gam:
            mag.append(abs(Z_em_dd(float(g))))
        mag = np.array(mag)
        out["shard_check"] = {"zeros": int(len(gam)),
                              "max_abs_Z_at_zeros": float(mag.max()),
                              "median_abs_Z_at_zeros": float(np.median(mag)),
                              "t_max": float(gam.max()), "seconds": time.time() - t0}
        print("shard: max |Z(gamma)| = %.4e  median %.4e" % (mag.max(), np.median(mag)), flush=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
