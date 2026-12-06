# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_double_double as D

mp.mp.dps = 60

def err_of(h, l, ref):
    return float((mp.mpf(float(h)) - mp.mpf(ref)) + mp.mpf(float(l)))

print('--- two_sum / two_prod sanity ---')
a = np.array(1.0); b = np.array(3.0e-17)
s, e = D.two_sum(a, b)
print('two_sum err = %.3e' % abs(float(s + e - mp.mpf(1.0) - mp.mpf('3e-17'))))
x = np.array(1.2345678901234567e10); y = np.array(1.0/3)
p, q = D.two_prod(x, y)
print('two_prod err = %.3e' % abs(float(p + q - mp.mpf(float(x)) * mp.mpf(float(y)))))

print('--- atanh series vs mpmath.log(m2) ---')
for xx in (3.0, 12345.0, 1e11):
    m, k = np.frexp(xx)
    small = m < 0.70710678118654752440
    m2 = np.where(small, m * 2.0, m)
    kk = (k - small.astype(np.int64)).astype(np.float64)
    num_h, num_l = D.two_sum(m2, -1.0)
    den_h, den_l = D.two_sum(m2, 1.0)
    y_h, y_l = D.dd_div(num_h, num_l, den_h, den_l)
    y2_h, y2_l = D.dd_mul(y_h, y_l, y_h, y_l)
    term_h, term_l = y_h.copy(), y_l.copy()
    acc_h, acc_l = y_h.copy(), y_l.copy()
    nterms = 0
    for j in range(1, 80):
        term_h, term_l = D.dd_mul(term_h, term_l, y2_h, y2_l)
        add_h, add_l = D.dd_mul(term_h, term_l, 1.0/(2*j+1), 0.0)
        acc_h, acc_l = D.dd_add(acc_h, acc_l, add_h, add_l)
        nterms = j
        if np.all(np.abs(add_h) < 1e-36*np.abs(acc_h)):
            break
    logm_h, logm_l = D.dd_mul_scalar(acc_h, acc_l, 2.0)
    ref_m2 = mp.log(mp.mpf(float(m2)))
    ref_y = (mp.mpf(float(m2)) - 1) / (mp.mpf(float(m2)) + 1)
    print('x=%.4g  m2=%.10f kk=%d  y_err=%.3e  series_err=%.3e (terms=%d)'
          % (xx, float(m2), int(kk), err_of(y_h, y_l, ref_y), err_of(logm_h, logm_l, ref_m2), nterms))
    kl_h, kl_l = D.dd_mul_scalar(D.LOG2_HI, D.LOG2_LO, kk)
    ref_kl = mp.mpf(int(kk)) * mp.log(2)
    print('        k*log2 err = %.3e' % err_of(kl_h, kl_l, ref_kl))
