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
Nf = float(N)
K = 10
s = complex(0.5, t)

print('--- float64 reference components ---')
tail1 = Nf**(1-s)/(s-1)
tail2 = 0.5*Nf**(-s)
print('tail1 = %+.12f %+.12fi' % (tail1.real, tail1.imag))
print('tail2 = %+.12f %+.12fi' % (tail2.real, tail2.imag))
corr = 0j
for k in range(1, K+1):
    b = E.BERNOULLI[k-1]/math.factorial(2*k)
    rf = 1+0j
    for j in range(2*k-1):
        rf *= (s+j)
    corr += b*rf*Nf**(-s-2*k+1)
print('corrections sum = %+.12f %+.12fi' % (corr.real, corr.imag))

print('--- dd components ---')
lN_h, lN_l = D.dd_log(np.array(Nf), np.array(0.0))
pN_h, pN_l = D.dd_mul(t, 0.0, lN_h, lN_l)
cN_h, cN_l, sN_h, sN_l = E.dd_cos_sin(pN_h, pN_l)
sqrtN_h, sqrtN_l = E.dd_sqrt_plain(np.array(Nf))
print('sqrtN (dd) = %.15f  expect %.15f' % (float(sqrtN_h), math.sqrt(Nf)))
print('cos(t log N) dd = %.15f  expect %.15f' % (float(cN_h), math.cos(t*math.log(Nf))))
print('sin(t log N) dd = %.15f  expect %.15f' % (float(sN_h), math.sin(t*math.log(Nf))))
ah, al = D.dd_mul(sqrtN_h, sqrtN_l, cN_h, cN_l)
bh, bl = D.dd_mul(-sqrtN_h, -sqrtN_l, sN_h, sN_l)
q1h, q1l, q2h, q2l = E.cdiv(ah, al, bh, bl, -0.5, 0.0, t, 0.0)
print('dd tail1 = %+.12f %+.12fi' % (float(q1h), float(q2h)))
inv_h, inv_l = E.dd_sqrt(np.array(Nf))
ah2, al2 = D.dd_mul(0.5, 0.0, inv_h, inv_l)
bh2, bl2 = D.dd_mul(inv_h, inv_l, cN_h, cN_l)
sh2, sl2 = D.dd_mul(inv_h, inv_l, sN_h, sN_l)
print('dd tail2 = %+.12f %+.12fi' % (float(D.dd_mul(ah2, al2, bh2, bl2)[0]), float(-D.dd_mul(ah2, al2, sh2, sl2)[0])))

print('--- dd corrections ---')
cr = np.array(0.0); ci = np.array(0.0)
for k in range(1, K+1):
    b = E.BERNOULLI[k-1]/math.factorial(2*k)
    sr_h = np.full(1, 0.5); sr_l = np.zeros(1)
    si_h = np.full(1, t); si_l = np.zeros(1)
    for j in range(2*k-1):
        nr_h, nr_l, ni_h, ni_l = E.cmul(sr_h, sr_l, si_h, si_l, 0.5+j, 0.0, 0.0, 0.0)
        sr_h, sr_l, si_h, si_l = nr_h, nr_l, ni_h, ni_l
    pwr = Nf**(-0.5-2*k)
    ah, al = D.dd_mul(pwr, 0.0, cN_h, cN_l)
    bh, bl = D.dd_mul(-pwr, 0.0, sN_h, sN_l)
    pr_h, pr_l, pi_h, pi_l = E.cmul(sr_h, sr_l, si_h, si_l, ah, al, bh, bl)
    cr = cr + b*pr_h; ci = ci + b*pi_h
print('dd corrections = %+.12f %+.12fi' % (float(cr), float(ci)))
