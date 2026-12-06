"""Accuracy check of the Euler-Maclaurin reference (cert/mp_em.py).

The 200-zero calibration showed |Z| ~ 4e-3 at the exact zeros when zeta is
computed with our Euler-Maclaurin reference, while mpmath's own zeta agrees
to 3e-13.  This script compares the two directly.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import mp_em
import mpmath as mp

mp.mp.dps = 40

for t in (14.134725141734695, 100.0, 396.3818542225922):
    s = mp.mpc(mp.mpf(1) / 2, mp.mpf(t))
    z1 = mp_em.zeta_em_mp(s, dps=40)
    z2 = mp.zeta(s)
    print("t=%-18g |zeta_em - zeta_mp| = %.4e" % (t, float(abs(z1 - z2))))
    for N in (64, 200, 1000):
        z3 = mp_em.zeta_em_mp(s, N=N, dps=40)
        print("    N=%-5d err=%.4e" % (N, float(abs(z3 - z2))))
    for K in (2, 4, 8, 12):
        z4 = mp_em.zeta_em_mp(s, dps=40, K=K)
        print("    K=%-3d err=%.4e" % (K, float(abs(z4 - z2))))
