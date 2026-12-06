# -*- coding: utf-8 -*-
import sys, math, json, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_double_double as D
import hardy_littlewood as H

tab = json.load(open(r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\hl_table_ld2.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])

def Z(t):
    t = float(t)
    c = float(H.correction(np.array([t]), grid, C, order=6)[0])
    return D.Z_dd(t, correction=c)

def Zf64(t):
    t = float(t)
    arr = np.array([t])
    c = float(H.correction(arr, grid, C, order=6)[0])
    return float(H.main_sum(arr)[0][0]) + c

mp.mp.dps = 30
print('%-8s %-20s %-14s %-14s %-14s' % ('n','gamma_ref','|dd-newton|','|f64-newton|','|Z_dd|'))
errs_dd = []; errs_f64 = []
for n in (1200, 1500, 2000, 2500, 3000, 4000):
    g0 = float(mp.im(mp.mp.zetazero(n)))
    for kernel, tag in ((Z, 'dd'), (Zf64, 'f64')):
        g = g0
        for _ in range(3):
            z = kernel(g)
            h = 1e-6 * max(1.0, abs(g))
            dz = (kernel(g + h) - kernel(g - h)) / (2 * h)
            if dz != 0:
                g = g - z / dz
        e = abs(g - g0)
        if tag == 'dd':
            errs_dd.append(e)
        else:
            errs_f64.append(e)
        if tag == 'dd':
            zdd = abs(Z(g))
        else:
            zdd = float('nan')
    print('%-8d %-20.12f %-14.3e %-14.3e %-14.3e' % (n, g0, errs_dd[-1], errs_f64[-1], zdd), flush=True)

print('max |dd-newton| = %.3e   max |f64-newton| = %.3e' % (max(errs_dd), max(errs_f64)))
