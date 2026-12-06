"""Numerical check of the Logan kernel normalisation used in buthe_psi_ce.py.

Büthe (arXiv:1410.7015, modified-PsiX.tex) uses

    eta_{c,eps}(t) = chi*_{[-eps,eps]}(t) * c/(2 eps sinh c) * I_0(c sqrt(1-(t/eps)^2))
    lambda_{c,eps} = ell_{c,eps}(i/2)
    (exp(./2) * eta_{c,eps})(t) = lambda_{c,eps} * exp(t/2)

and defines phi_{x,c,eps}(t) = lambda^{-1} (chi_{[0,log x]} exp(./2) * eta)(t),
so that phi(t) = exp(t/2) exactly whenever [t-eps, t+eps] lies inside
[0, log x].  This script checks all of that numerically.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import buthe_psi_ce as B
import mpmath as mp

mp.mp.dps = 30

c, eps = 9.605, 0.034940
lam = mp.mpf(B.lambda_ce(c, eps))
print("lambda =", mp.nstr(lam, 20))

mass = mp.quad(lambda u: B.eta_ce(c, eps, u), [-eps, eps])
print("int eta =", mp.nstr(mass, 20))

conv0 = mp.quad(lambda u: mp.exp(-u / 2) * B.eta_ce(c, eps, u), [-eps, eps])
print("int e^{-u/2} eta(u) du  (should be lambda) =", mp.nstr(conv0, 20))

x = 10000.0
lx = mp.log(mp.mpf(x))
for t in (mp.mpf('0.6931471805599453'), mp.mpf('4'), mp.mpf('9.0')):
    a = max(mp.mpf(0), t - mp.mpf(eps))
    b = min(lx, t + mp.mpf(eps))
    val = mp.quad(lambda y: mp.exp(y / 2) * B.eta_ce(c, eps, t - y), [a, b]) / lam
    print("t=%s  phi=%s   exp(t/2)=%s   ratio=%s"
          % (mp.nstr(t, 12), mp.nstr(val, 20), mp.nstr(mp.exp(t / 2), 20),
             mp.nstr(val / mp.exp(t / 2), 20)))

print("eta(0) =", mp.nstr(B.eta_ce(c, eps, 0), 20))
print("eta(eps/2) =", mp.nstr(B.eta_ce(c, eps, mp.mpf(eps) / 2), 20))
