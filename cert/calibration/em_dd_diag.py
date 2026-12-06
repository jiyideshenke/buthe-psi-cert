# -*- coding: utf-8 -*-
import sys, math, os
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import em_dd as E

mp.mp.dps = 40
t = 396.3818542225922
N = max(400, int(math.ceil(2.5*t)))
print('N =', N)

def zeta_em_f64(t, N, K=10):
    s = complex(0.5, t)
    n = np.arange(1, N, dtype=np.float64)
    logn = np.log(n)
    partial = np.exp(-s*logn).sum()
    N_ = float(N)
    out = partial + N_**(1-s)/(s-1) + 0.5*N_**(-s)
    for k in range(1, K+1):
        b = E.BERNOULLI[k-1]/math.factorial(2*k)
        rf = 1+0j
        for j in range(2*k-1):
            rf *= (s+j)
        out = out + b*rf*N_**(-s-2*k+1)
    return out

zf = zeta_em_f64(t, N)
print('float64 EM zeta  =', zf)
ref = mp.zeta(mp.mpc(mp.mpf(1)/2, mp.mpf(t)))
print('mpmath   zeta    =', mp.re(ref), '+', mp.im(ref), 'i')
print('abs diff          =', abs(complex(zf)-complex(ref)))

print()
print('--- components (float64) ---')
s = complex(0.5, t)
n = np.arange(1, N, dtype=np.float64)
logn = np.log(n)
partial = np.exp(-s*logn).sum()
N_ = float(N)
tail1 = N_**(1-s)/(s-1)
tail2 = 0.5*N_**(-s)
print('partial  =', partial)
print('tail1    =', tail1)
print('tail2    =', tail2)
print('partial+tail1+tail2 =', partial+tail1+tail2)
print('target (mpmath)     =', complex(ref))
