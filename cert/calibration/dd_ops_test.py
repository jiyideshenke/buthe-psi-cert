# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_double_double as D

mp.mp.dps = 60

def derr(h, l, ref):
    return float((mp.mpf(float(h)) - mp.mpf(ref)) + mp.mpf(float(l)))

print('--- dd_add ---')
for ah, al, bh, bl in ((0.143, 1e-20, -1.4e-4, 1e-22), (25.3, 1e-15, -25.0, -3e-16), (1.0, 0.0, 3e-17, 0.0)):
    h, l = D.dd_add(np.array(ah), np.array(al), np.array(bh), np.array(bl))
    ref = mp.mpf(ah) + mp.mpf(al) + mp.mpf(bh) + mp.mpf(bl)
    print('  (%g,%g)+(%g,%g) -> err %.3e' % (ah, al, bh, bl, derr(h, l, ref)))

print('--- dd_mul ---')
for ah, al, bh, bl in ((0.142857, 1e-20, 0.0204, 1e-22), (25.3, 1e-15, 36.0, 0.0), (1.1e12, 1e-4, 0.5, 0.0)):
    h, l = D.dd_mul(np.array(ah), np.array(al), np.array(bh), np.array(bl))
    ref = (mp.mpf(ah) + mp.mpf(al)) * (mp.mpf(bh) + mp.mpf(bl))
    print('  (%g,%g)*(%g,%g) -> err %.3e' % (ah, al, bh, bl, derr(h, l, ref)))

print('--- dd_mul_scalar ---')
for ah, al, c in ((0.69314718055994530942, 2.31904681384629955842e-17, 36.0), (23.5, 1e-15, 5.0e10)):
    h, l = D.dd_mul_scalar(np.array(ah), np.array(al), c)
    ref = (mp.mpf(ah) + mp.mpf(al)) * mp.mpf(c)
    print('  (%g,%g)*%g -> err %.3e' % (ah, al, c, derr(h, l, ref)))

print('--- plain float64 series for comparison (same terms) ---')
y = -1.0/7.0
acc = 0.0
term = y
for j in range(0, 40):
    acc += term/(2*j+1)
    term *= y*y
    if abs(term/(2*j+3)) < 1e-36*abs(acc):
        break
print('  float64 series err = %.3e' % float(abs(2*acc - mp.log(mp.mpf(3)/4))))
