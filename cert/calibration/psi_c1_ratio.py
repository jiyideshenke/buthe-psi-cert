# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
import numpy as np
import mpmath as mp
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import hl_closed_form as H

mp.mp.dps = 50
CERT = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert'

tab = json.load(open(CERT + r'\hl_table_ld2.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])
n = len(grid)

print('--- C0: closed Psi(2p) vs extracted table ---')
w0 = 0.0
ratios1 = []
for i in range(n):
    p = float(grid[i])
    d = H.psi_derivs(2*p, 9)
    c0 = float(mp.re(d[0]))
    c1 = float(mp.re(-(mp.mpf(1)/3) * (2*mp.pi)**mp.mpf('-2') * d[3]))
    w0 = max(w0, abs(c0 - float(C[i][0])))
    if float(C[i][1]) != 0.0:
        ratios1.append((p, float(C[i][1]) / c1 if c1 != 0 else float('nan')))
print('max |closed C0 - table C0| = %.3e' % w0)

rr = np.array([r for _, r in ratios1])
print('C1 ratio table/closed: n=%d  min=%.6f  max=%.6f  median=%.6f' % (len(rr), rr.min(), rr.max(), np.median(rr)))
print('sqrt(2pi) = %.10f   1/sqrt(2pi) = %.10f' % (math.sqrt(2*math.pi), 1/math.sqrt(2*math.pi)))
print('sample ratios (p, table/closed):')
for p, r in ratios1[::max(1, len(ratios1)//12)][:12]:
    print('   p=%-10.6f ratio=%.8f' % (p, r))
