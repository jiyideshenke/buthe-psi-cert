# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_double_double as D

mp.mp.dps = 60
print('--- dd_log unit test ---')
for x in (1e11, 2*math.pi, 12345.0, 1.0, 0.5, 3.0):
    h, l = D.dd_log(np.array(float(x)), np.array(0.0))
    ref = mp.log(mp.mpf(x))
    err = float((mp.mpf(float(h)) - mp.mpf(ref)) + mp.mpf(float(l)))
    print('x=%-22.12g  dd_log err=%.3e' % (x, err))

print('--- dd_log with a non-zero low word (2*pi) ---')
h, l = D.dd_log(np.array(D.PI_HI*2), np.array(D.PI_LO*2))
ref = mp.log(2*mp.pi)
print('err = %.3e' % float((h - ref) + l))

print('--- per-n phase error after removing the constant offset ---')
for t in (1e9, 1e11):
    n = np.array([1.0, 7.0, 12345.0, 999999.0], dtype=np.float64)
    hi, lo = D.theta_phase(t, n)
    tt = mp.mpf(t)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    ds = []
    for i in range(len(n)):
        ref = th - tt*mp.log(mp.mpf(int(n[i])))
        d = float((hi[i] - ref) + lo[i])
        d = (d + math.pi) % (2*math.pi) - math.pi
        ds.append(d)
    ds = np.array(ds)
    print('t=%.1e  offsets: %s   spread=%.3e' % (t, np.array2string(ds, precision=3), ds.max()-ds.min()))
