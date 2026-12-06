# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import hardy_littlewood as H

mp.mp.dps = 30
TWO_PI = 2*math.pi
tab = json.load(open(r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\hardy_littlewood_table.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])

def zref(t):
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

print('%-12s %-6s %-9s %-14s %-14s %-14s %-14s' % ('t','N','p','Chat_needed','table_sum','diff','abs_err_corrected'))
for t in (1669.38, 6555.18, 25977.8, 103427.0, 412740.0, 1.64903e6, 6.59226e6):
    u = t/TWO_PI
    N = int(math.floor(math.sqrt(u)))
    p = math.sqrt(u) - N
    parity = 1.0 if N % 2 == 1 else -1.0
    n = np.arange(1, N+1, dtype=np.float64)
    ph = float(H.theta(t)) - t*np.log(n)
    ms = 2.0*float(np.sum(n**-0.5*np.cos(ph)))
    ze = zref(t)
    needed = parity*float(ze-ms)*u**0.25
    cm = H.lagrange_interp(grid, C, np.array([p]), order=6)[0]
    tabsum = sum(cm[m]*u**(-0.5*m) for m in range(len(cm)))
    corr = parity*u**-0.25*tabsum
    err = abs(float(ze) - ms - corr)
    print('%-12.6g %-6d %-9.5f %-14.8f %-14.8f %-14.3e %-14.3e' % (t, N, p, needed, tabsum, needed-tabsum, err))

print()
print('table C0 at p=0.3 (interp):', H.lagrange_interp(grid, C, np.array([0.3]), order=6)[0])
print('table row near p=0.3:', [(grid[i], C[i]) for i in range(305, 310)])
