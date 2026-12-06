# -*- coding: utf-8 -*-
import sys, math, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import torch
import gpu_gram_scan as G

mp.mp.dps = 30
dev = torch.device('cpu')
TBL = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\hardy_littlewood_table.json'
K = G.Kernel(TBL, dev, em_until=1e4, em_factor=2.5)

def zref(t):
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.mp.rs_zeta(s) if t >= 1e4 else mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

hdr = '%-12s %-14s %-14s %-14s %-22s' % ('t', 'Z_ref', 'Z_em', 'Z_rs+corr', 'err_em / err_rs')
print(hdr)
for t in (100.0, 316.23, 1000.0, 3162.3, 10000.0, 31623.0, 100000.0, 316227.8):
    arr = np.array([t])
    t0 = time.time()
    try:
        zem = K.Z_em(arr)[0]
    except Exception as e:
        zem = float('nan')
    tem = time.time() - t0
    t0 = time.time()
    try:
        zrs = K.Z_rs(arr)[0]
    except Exception as e:
        zrs = float('nan')
    trs = time.time() - t0
    ref = float(zref(t))
    line = '%-12.6g %-14.9g %-14.9g %-14.9g  %10.3e / %10.3e   (%.2fs/%.2fs)'
    print(line % (t, ref, zem, zrs, abs(zem-ref), abs(zrs-ref), tem, trs), flush=True)
