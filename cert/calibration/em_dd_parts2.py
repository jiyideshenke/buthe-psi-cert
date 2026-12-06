# -*- coding: utf-8 -*-
import sys, math, os
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import em_dd as E
import rs_double_double as D

mp.mp.dps = 40
t = 396.3818542225922
N = max(400, int(math.ceil(2.5*t)))
n = np.arange(1, N, dtype=np.float64)

w_h, w_l = E.dd_sqrt(n)
ln_h, ln_l = D.dd_log(n, np.zeros_like(n))
ph_h, ph_l = D.dd_mul(t, 0.0, ln_h, ln_l)
c_h, c_l, s_h, s_l = E.dd_cos_sin(ph_h, ph_l)
print('phase  t*log(n) first 3 (dd):', [float(ph_h[i]) for i in range(3)], 'expect', [t*math.log(n[i]) for i in range(3)])
print('cos(phase) first 3 (dd):', [float(c_h[i]) for i in range(3)], 'expect', [math.cos(t*math.log(n[i])) for i in range(3)])
print('sin(phase) first 3 (dd):', [float(s_h[i]) for i in range(3)], 'expect', [math.sin(t*math.log(n[i])) for i in range(3)])
print('w=1/sqrt(n) first 3 (dd):', [float(w_h[i]) for i in range(3)], 'expect', [1/math.sqrt(n[i]) for i in range(3)])

tr_h, tr_l = D.dd_mul(w_h, w_l, c_h, c_l)
ti_h, ti_l = D.dd_mul(w_h, w_l, s_h, s_l)
acc_r = np.array(0.0); acc_i = np.array(0.0); cr = np.array(0.0); ci = np.array(0.0)
for i in range(len(n)):
    ar = float(tr_h[i]); ai = float(ti_h[i])
    s = acc_r + ar; cr = cr + ((acc_r - s) + ar) + float(tr_l[i]); acc_r = s
    s = acc_i - ai; ci = ci + ((acc_i - s) - ai) + float(ti_l[i]); acc_i = s
part_r = float(acc_r + cr); part_i = float(acc_i + ci)
print()
print('dd partial   = %.12f %+.12fi' % (part_r, part_i))
s = complex(0.5, t)
ref_part = np.exp(-s*np.log(n)).sum()
print('f64 partial  = %.12f %+.12fi' % (ref_part.real, ref_part.imag))
