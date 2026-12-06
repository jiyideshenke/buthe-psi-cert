# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
import numpy as np
import mpmath as mp
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import hl_closed_form as H

mp.mp.dps = 50
CERT = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert'
tab = json.load(open(CERT + r'\hl_closed_table.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])

for t in (1.334e4, 1.334e6, 1.334e8, 1.334e11):
    u = t / (2*math.pi)
    N = int(math.floor(math.sqrt(u)))
    p = math.sqrt(u) - N
    # reference Z at 60 dps (mpmath rs_zeta) and the plain main sum in mpmath
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.mp.rs_zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    ref = mp.re(mp.exp(mp.j*th)*z)
    # main sum with mpmath at 40 dps (exact phase, no float64 error)
    mp.mp.dps = 40
    thmp = mp.re(mp.exp(mp.j*(mp.arg(g) - (tt/2)*mp.log(mp.pi))))
    n = list(range(1, N+1))
    th_s = mp.mpf(thmp)
    ms = 2*mp.fsum([n_**mp.mpf(-0.5)*mp.cos(th_s - tt*mp.log(n_)) for n_ in n])
    needed = (ref - ms) * (-1)**(N-1) * u**mp.mpf(0.25)
    d = H.psi_derivs(2*p, 3)
    c0 = mp.re(d[0]); c1 = mp.re(-(mp.mpf(1)/3)*(2*mp.pi)**mp.mpf('-2')*d[3])
    closed = c0 + c1*u**mp.mpf(-0.5)
    print('t=%10.3g  N=%7d  p=%.6f' % (t, N, p))
    print('   needed (scaled)  = %.12f' % float(needed))
    print('   closed C0+C1*u^-1/2 = %.12f' % float(closed))
    print('   diff = %.3e' % abs(float(needed)-float(closed)))
    mp.mp.dps = 50
