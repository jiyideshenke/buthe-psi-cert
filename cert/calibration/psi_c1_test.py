# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
import numpy as np
import mpmath as mp

mp.mp.dps = 50
CERT = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert'

def Psi(u):
    u = mp.mpf(u)
    num = mp.cos(mp.pi * (u**2/2 - u - mp.mpf(1)/8))
    den = mp.cos(mp.pi * u)
    if den == 0:
        dnum = -mp.pi*(u-1)*mp.sin(mp.pi*(u**2/2 - u - mp.mpf(1)/8))
        dden = -mp.pi*mp.sin(mp.pi*u)
        return dnum/dden
    return num/den

tab = json.load(open(CERT + r'\hl_table_ld2.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])
n = len(grid)
print('npts =', n)
print()
print('%-10s %-18s %-18s %-11s' % ('p', 'closed C1', 'table C1', 'diff'))
w1 = 0.0
for idx in (0, 40, 100, 200, 256, 300, 400, 512):
    if idx >= n: continue
    p = float(grid[idx])
    d3 = mp.diff(Psi, 2*p, 3)
    closed = float(-(mp.mpf(1)/3) * (2*mp.pi)**mp.mpf('-1.5') * d3)
    tabc1 = float(C[idx][1])
    w1 = max(w1, abs(closed-tabc1))
    print('%-10.6f %-18.12f %-18.12f %-11.3e' % (p, closed, tabc1, abs(closed-tabc1)))
print('worst |closed C1 - table C1| = %.3e' % w1)
