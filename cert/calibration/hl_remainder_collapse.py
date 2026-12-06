# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_hardylittlewood as R

mp.mp.dps = 30
TWO_PI = 2*math.pi

def z_exact(t):
    tt = mp.mpf(t)
    s = mp.zeta(mp.mpc(mp.mpf(1)/2, tt))
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*s)

def main_sum(t):
    N = int(math.floor(math.sqrt(t/TWO_PI)))
    n = np.arange(1, N+1, dtype=np.float64)
    th = R.theta(t)
    ph = th - t*np.log(n)
    return 2.0*float(np.sum(n**-0.5*np.cos(ph))), N

rows = []
for p in [0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95]:
    for N in (10, 30, 100):
        t = TWO_PI*(N+p)**2
        zex = z_exact(t)
        ms, Nn = main_sum(t)
        u = t/TWO_PI
        Rneed = float(zex) - ms
        # scaled remainder, with parity sign removed
        parity = 1.0 if (Nn % 2 == 1) else -1.0
        chat = parity * Rneed * u**0.25
        rows.append({'p': p, 'N': Nn, 't': t, 'u': u, 'R_needed': Rneed,
                     'C_hat': chat, 'err_abs': abs(Rneed)})

print('%-6s %-5s %-12s %-14s %-14s' % ('p','N','t','R_needed','C_hat'))
for r in rows:
    print('%-6.2f %-5d %-12.4g %-14.6g %-14.6g' % (r['p'], r['N'], r['t'], r['R_needed'], r['C_hat']))

print()
print('--- collapse test: for fixed p, C_hat across N ---')
for p in sorted(set(r['p'] for r in rows)):
    vals = [r['C_hat'] for r in rows if r['p']==p]
    if len(vals)>1:
        sp = max(vals)-min(vals)
        print('p=%.2f  C_hat = %s   spread=%.3e' % (p, ['%.6f'%v for v in vals], sp))

print()
print('--- compare with classical C0(p)=cos(2pi(p-1/16))/cos(2pi p) ---')
for p in sorted(set(r['p'] for r in rows)):
    v = [r['C_hat'] for r in rows if r['p']==p][-1]
    c0 = math.cos(TWO_PI*(p-1/16))/math.cos(TWO_PI*p)
    print('p=%.2f  C_hat=%-12.6g  C0_classical=%-12.6g  ratio=%.6f' % (p, v, c0, v/c0 if c0 else float('nan')))
