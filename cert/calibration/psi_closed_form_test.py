# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
import numpy as np
import mpmath as mp

mp.mp.dps = 50
CERT = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert'

def Psi(u):
    """Psi(u) = cos(pi(u^2/2 - u - 1/8)) / cos(pi u), entire (removable poles)."""
    u = mp.mpf(u)
    num = mp.cos(mp.pi * (u**2/2 - u - mp.mpf(1)/8))
    den = mp.cos(mp.pi * u)
    if den == 0:
        # removable singularity: use l'Hopital
        dnum = -mp.pi*(u-1)*mp.sin(mp.pi*(u**2/2 - u - mp.mpf(1)/8))
        dden = -mp.pi*mp.sin(mp.pi*u)
        return dnum/dden
    return num/den

tab = json.load(open(CERT + r'\hl_table_ld2.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])
print('%-10s %-16s %-16s %-12s' % ('p', 'Psi(2p) closed', 'table C0', 'diff'))
worst = 0.0
for idx in (0, 20, 40, 100, 200, 256, 300, 400, 512, 700, 768, 800, 900, 1024):
    p = float(grid[idx])
    closed = float(Psi(2*p))
    tab_c0 = float(C[idx][0])
    d = abs(closed - tab_c0)
    worst = max(worst, d)
    print('%-10.6f %-16.10f %-16.10f %-12.3e' % (p, closed, tab_c0, d))
print('worst |Psi(2p) - table C0| = %.3e' % worst)

print()
print('--- C_1 closed form vs table (derivative by mpmath diff) ---')
for idx in (128, 256, 384, 512, 640, 768, 896):
    p = float(grid[idx])
    f = lambda x: Psi(x)
    d3 = mp.diff(f, 2*p, 3)
    closed = float(-(mp.mpf(1)/3) * (2*mp.pi)**mp.mpf(-1.5) * d3)
    tab_c1 = float(C[idx][1])
    print('p=%-8.5f closed=%-16.10f table=%-16.10f diff=%.3e' % (p, closed, tab_c1, abs(closed-tab_c1)))
