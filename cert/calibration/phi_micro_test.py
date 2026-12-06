"""Micro-test of phi_{x,c,eps}(t) for a few t values (kernel variable form)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import buthe_psi_ce as B
import mpmath as mp

mp.mp.dps = 30

x = 10000.0
c, eps = B.buthe_params(x)
lam = mp.mpf(B.lambda_ce(c, eps))
lx = mp.log(mp.mpf(x))
print("c=%s eps=%s lambda=%s" % (c, eps, mp.nstr(lam, 18)))

print("eta_part(0) =", mp.nstr(B.eta_part(c, eps, 0), 18))
print("eta_part(eps/2) =", mp.nstr(B.eta_part(c, eps, mp.mpf(eps) / 2), 18))
print("eta_part(eps) =", mp.nstr(B.eta_part(c, eps, mp.mpf(eps)), 18))

for t in (mp.mpf(2) * mp.log(mp.mpf(97)), mp.mpf(2) * mp.log(mp.mpf(7)),
          mp.mpf(2) * mp.log(mp.mpf(5)), mp.mpf(3) * mp.log(mp.mpf(2))):
    u_lo = max(mp.mpf(-eps), t - lx)
    u_hi = min(mp.mpf(eps), t)
    val = mp.quad(lambda u: mp.exp((t - u) / 2) * B.eta_part(c, eps, u), [u_lo, u_hi])
    phi = val / lam
    print("t=%s  u_range=[%s, %s]  integral=%s  phi=%s  exp(t/2)=%s  ratio=%s"
          % (mp.nstr(t, 14), mp.nstr(u_lo, 12), mp.nstr(u_hi, 12),
             mp.nstr(val, 18), mp.nstr(phi, 18), mp.nstr(mp.exp(t / 2), 18),
             mp.nstr(phi / mp.exp(t / 2), 18)))
