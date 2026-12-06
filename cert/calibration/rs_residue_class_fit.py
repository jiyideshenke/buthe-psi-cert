# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import rs_hardylittlewood as R

def fit(phase, alpha, ts, zex):
    ns = np.floor(np.sqrt(ts / R.TWO_PI)).astype(np.int64)
    nmax = int(ns.max())
    ni = np.arange(1, nmax+1)
    n = ni.astype(np.float64)
    w = n ** (-alpha)
    rows = []
    for i, t in enumerate(ts):
        th = R.theta(t)
        if phase == 'nlogt':
            ph = th - n * math.log(t)
        else:
            ph = th - t * np.log(n)
        v = np.zeros(nmax)
        v[:ns[i]] = 2.0 * w[:ns[i]] * np.cos(ph[:ns[i]])
        rows.append(v)
    A = np.array(rows)
    y = np.real(zex)
    # design: per residue class of n (mod 4)
    M = np.zeros((len(ts), 4))
    for r in range(4):
        sel = (ni % 4) == r
        M[:, r] = A[:, sel].sum(axis=1)
    sol, *_ = np.linalg.lstsq(M, y, rcond=None)
    resid = y - M @ sol
    return sol, resid, ts

ts = R.grid(2, 5, 4)
zex = R.z_exact_mp(ts, dps=40)
print('t grid:', [float(x) for x in ts])
for phase in ('nlogt','tlogn'):
    for alpha in (0.25, 0.5):
        sol, resid, tt = fit(phase, alpha, ts, zex)
        print('%s alpha=%.2f  c(n mod 4) = %s' % (phase, alpha, np.array2string(sol, precision=4)))
        print('    |resid| = %s' % np.array2string(np.abs(resid), precision=5, max_line_width=200))
        print('    |resid|*t^0.25 = %s' % np.array2string(np.abs(resid)*tt**0.25, precision=4, max_line_width=200))

print()
print('--- reference: plain (no residue fit) residuals ---')
for phase, alpha in (('nlogt',0.25), ('tlogn',0.5)):
    ms = R.rs_sum(ts, alpha=alpha, chi=False, phase=phase)
    e = np.abs(ms - np.real(zex))
    print('%s alpha=%.2f plain: |e|*t^0.25 = %s' % (phase, alpha, np.array2string(e*ts**0.25, precision=4, max_line_width=200)))
