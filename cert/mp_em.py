"""Euler-Maclaurin reference for zeta(1/2+it) in mpmath.

mpmath's own Riemann-Siegel path (mp.zeta on the critical line) is limited:
rs_zeta raises "Riemann-Siegel can not compute with such precision" for
small t at 40 dps, and for t >= 1e4 its accuracy is capped well above
1e-30.  The kernel error measurements therefore need an independent
reference; this module provides one: the classical Euler-Maclaurin formula,

    zeta(s) = sum_{n=1}^{N-1} n^{-s} + N^{1-s}/(s-1) + N^{-s}/2
              + sum_{k>=1} B_{2k}/(2k)! (s)_{2k-1} N^{-s-2k+1} + ...

evaluated in mpmath at arbitrary precision.  It is slow (O(N) terms) but
unrestricted in precision, and it is the same algorithm the production
kernel uses for t < 1e4 (there in double-double).

Usage:
    from mp_em import zeta_em_mp, Z_em_mp
"""

import math


_BERNOULLI_CACHE = {}


def _bernoulli(k, dps):
    """Cached Bernoulli numbers (mp.bernoulli is expensive and dominates the
    cost of zeta_em_mp when it is called inside Newton iterations)."""
    import mpmath as mp
    key = (2 * k, dps)
    if key not in _BERNOULLI_CACHE:
        mp.mp.dps = dps
        _BERNOULLI_CACHE[key] = mp.bernoulli(2 * k)
    return _BERNOULLI_CACHE[key]


def zeta_em_mp(s, N=None, dps=40, K=12):
    """zeta(s) by Euler-Maclaurin with N terms and K Bernoulli corrections."""
    import mpmath as mp
    mp.mp.dps = dps
    s = mp.mpc(s)
    if N is None:
        N = max(64, int(math.ceil(2.5 * abs(mp.im(s)))))
    total = mp.fsum([mp.power(n, -s) for n in range(1, N)])
    total += mp.power(N, 1 - s) / (s - 1)
    total += mp.power(N, -s) / 2
    for k in range(1, K + 1):
        B = _bernoulli(k, dps)
        rf = mp.mpf(1)
        for j in range(2 * k - 1):
            rf *= (s + j)
        total += B / mp.factorial(2 * k) * rf * mp.power(N, -s - 2 * k + 1)
    return total


def theta_mp(t, dps=40):
    """theta(t) = arg Gamma(1/4 + it/2) - (t/2) log pi."""
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    return mp.arg(g) - (tt / 2) * mp.log(mp.pi)


def Z_em_mp(t, N=None, dps=40, K=12):
    """Z(t) = Re(e^{i theta(t)} zeta(1/2+it)) with zeta by Euler-Maclaurin."""
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    z = zeta_em_mp(mp.mpc(mp.mpf(1) / 2, tt), N=N, dps=dps, K=K)
    return mp.re(mp.exp(mp.j * theta_mp(tt, dps)) * z)


def Z_zeta_mp(t, dps=40):
    """Z(t) from mpmath's generic zeta (its own algorithm choice)."""
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    z = mp.zeta(mp.mpc(mp.mpf(1) / 2, tt))
    return mp.re(mp.exp(mp.j * theta_mp(tt, dps)) * z)
