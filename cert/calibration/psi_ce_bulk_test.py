"""Locate the discrepancy in the prime-based psi_{c,eps} computation.

The bulk of the prime sum (p^m <= x e^{-eps}) should reproduce
psi(x e^{-eps}) exactly, because there phi(t) = e^{t/2} = p^{m/2}.  This
script compares the two directly, prime power by prime power.
"""

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import buthe_psi_ce as B
import mpmath as mp

mp.mp.dps = 30

x = 10000.0
c, eps = B.buthe_params(x)
lo = x * math.exp(-eps)

limit = int(math.ceil(x * math.exp(eps)))
is_prime = np.ones(limit + 1, dtype=bool)
is_prime[:2] = False
for i in range(2, int(math.isqrt(limit)) + 1):
    if is_prime[i]:
        is_prime[i * i::i] = False
primes = np.nonzero(is_prime)[0]

sieve_psi_lo = 0.0
bulk = mp.mpf(0)
worst = []
for p in primes:
    p = int(p)
    pk = float(p)
    m = 1
    while pk <= lo:
        sieve_psi_lo += math.log(p)
        t = m * mp.log(mp.mpf(pk))
        a = max(mp.mpf(0), t - mp.mpf(eps))
        b = min(mp.log(mp.mpf(x)), t + mp.mpf(eps))
        val = mp.quad(lambda y: mp.exp(y / 2) * B.eta_part(c, eps, t - y), [a, b])
        lam = mp.mpf(B.lambda_ce(c, eps))
        phi = val / lam
        term = mp.log(mp.mpf(p)) / mp.sqrt(mp.mpf(pk)) * phi
        bulk += term
        expect = mp.log(mp.mpf(p))
        if m >= 2:
            worst.append((abs(term - expect), int(p), m, float(pk),
                          float(term), float(expect)))
        pk *= float(p)
        m += 1
        if m > 40:
            break

print("x e^{-eps} =", mp.nstr(mp.mpf(lo), 20))
print("sieve psi(x e^{-eps}) =", "%.10e" % sieve_psi_lo)
print("bulk via phi          =", mp.nstr(bulk, 20))
print("difference            =", mp.nstr(mp.mpf(sieve_psi_lo) - bulk, 20))
worst.sort(reverse=True)
print("worst m>=2 terms (|term-log p|, p, m, p^m, term, log p):")
for w5 in worst[:8]:
    print("   %.3e  p=%d m=%d p^m=%.1f term=%.8f logp=%.8f" % w5)
