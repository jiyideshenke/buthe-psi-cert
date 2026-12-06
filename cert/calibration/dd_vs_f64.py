# -*- coding: utf-8 -*-
import sys, math, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import hardy_littlewood as H
import rs_double_double as D

tab = json.load(open(r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\hl_table_ld2.json', encoding='utf-8')) if False else None
import json
tab = json.load(open(r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\hl_table_ld2.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])

def corr(t):
    arr = np.array([float(t)])
    return float(H.correction(arr, grid, C, order=6)[0])

def Z_f64(t):
    arr = np.array([float(t)])
    return float(H.main_sum(arr)[0][0])

def mpZ(t, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.mp.rs_zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return float(mp.re(mp.exp(mp.j*th)*z))

print('%-12s %-14s %-14s %-14s' % ('t','|Z_f64+cor-Z|','|Z_dd+cor-Z|','ratio'))
for t in (1e6, 1e8, 1e9, 1e10, 1e11):
    t0 = time.time()
    ref = mpZ(t)
    ef = abs(Z_f64(t) + corr(t) - ref)
    ed = abs(D.Z_dd(t, correction=corr(t)) - ref)
    print('%-12.3g %-14.4e %-14.4e %-14.2f  (%.1fs)' % (t, ef, ed, ef/ed if ed else float('nan'), time.time()-t0), flush=True)
