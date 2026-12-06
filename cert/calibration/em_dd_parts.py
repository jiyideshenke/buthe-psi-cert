# -*- coding: utf-8 -*-
import sys, math, os
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import em_dd as E

mp.mp.dps = 50
print('--- dd_cos_sin ---')
for x in (0.5, 3.7, 100.25, 12345.678):
    c, cl, s, sl = E.dd_cos_sin(np.array([x]), np.array([0.0]))
    cv = float(c[0] + cl[0])
    sv = float(s[0] + sl[0])
    print('x=%12.6f cos err=%.3e  sin err=%.3e' % (x, abs(cv-mp.cos(mp.mpf(x))), abs(sv-mp.sin(mp.mpf(x)))))

print('--- dd_sqrt (1/sqrt(n)) ---')
for n in (2.0, 10.0, 1000.0, 100000.0):
    h, l = E.dd_sqrt(np.array([n]))
    v = float(h[0] + l[0])
    print('n=%10.1f  1/sqrt(n) err=%.3e' % (n, abs(v - 1/mp.sqrt(mp.mpf(n)))))

print('--- dd_log(n) ---')
for n in (2.0, 10.0, 1000.0, 100000.0):
    import rs_double_double as D
    h, l = D.dd_log(np.array([n]), np.array([0.0]))
    v = float(h[0] + l[0])
    print('n=%10.1f  log err=%.3e' % (n, abs(v - mp.log(mp.mpf(n)))))
