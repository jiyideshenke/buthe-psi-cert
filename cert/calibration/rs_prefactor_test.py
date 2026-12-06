# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import rs_hardylittlewood as R

TWO_PI = 2*math.pi
ts = R.grid(2, 5, 4)
zex = R.z_exact_mp(ts, dps=40)
y = np.real(zex)

def design(phase, alpha, prefactor, chi_mode):
    ns = np.floor(np.sqrt(ts / TWO_PI)).astype(np.int64)
    nmax = int(ns.max())
    ni = np.arange(1, nmax+1)
    n = ni.astype(np.float64)
    rows = []
    for i, t in enumerate(ts):
        th = R.theta(t)
        ph = (th - n*math.log(t)) if phase=='nlogt' else (th - t*np.log(n))
        w = n ** (-alpha)
        if chi_mode == 'chi4':
            w = w * R.chi_coef(ni)
        v = np.zeros(nmax)
        m = ns[i]
        v[:m] = 2.0 * w[:m] * np.cos(ph[:m])
        if prefactor:
            v[:m] *= (t/TWO_PI)**0.25
        rows.append(v)
    return np.array(rows)

print('%-8s %-6s %-10s %-8s %-14s %-10s' % ('phase','alpha','prefactor','chi','max|e|*t^0.25','slope'))
best = []
for phase in ('nlogt','tlogn'):
    for alpha in (0.25, 0.5):
        for prefactor in (False, True):
            for chi_mode in ('none','chi4'):
                A = design(phase, alpha, prefactor, chi_mode)
                err = np.abs(A.sum(axis=1) - y)
                e = float(np.max(err*ts**0.25))
                sl = R.fit_exponent(ts, err)
                print('%-8s %-6.2f %-10s %-8s %-14.4f %-10.4f' % (phase, alpha, prefactor, chi_mode, e, sl))
                best.append((e, phase, alpha, prefactor, chi_mode, sl))
best.sort()
print()
print('BEST:', best[0])
