# -*- coding: utf-8 -*-
import sys, math, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import hardy_littlewood as H

mp.mp.dps = 30
TWO_PI = 2*math.pi

def zref(t, method='zeta'):
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    if method == 'rs':
        z = mp.mp.rs_zeta(s)
    else:
        z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

p = 0.3
print('N, t, Chat (from mp.zeta), Chat (from rs_zeta), diff(zeta,rs)')
for N in (16, 32, 64, 128, 256, 512, 1024):
    t = TWO_PI*(N+p)**2
    u = t/TWO_PI
    parity = -1.0 if N % 2 == 0 else 1.0
    n = np.arange(1, N+1, dtype=np.float64)
    ph = float(H.theta(t)) - t*np.log(n)
    ms = 2.0*float(np.sum(n**-0.5*np.cos(ph)))
    t0 = time.time()
    ze = zref(t, 'zeta')
    te = time.time()-t0
    try:
        zr = zref(t, 'rs')
        d = float(ze)-float(zr)
    except Exception as e:
        zr = float('nan'); d = float('nan')
    ce = parity*float(ze-ms)*u**0.25
    cr = parity*(float(zr)-ms)*u**0.25 if zr == zr else float('nan')
    print('%5d %12.6g  %18.12f  %18.12f  %12.3e   (zeta %.2fs)' % (N, t, ce, cr, d, te))

print()
print('--- fit quality for several N-sets (p=0.3, 3 or 4 coefficients) ---')
for Ns, k in [((16,32,64,128),3), ((64,128,256,512),3), ((64,128,256,512,1024),4), ((16,32,64,128,256,512,1024),4)]:
    xs=[]; ys=[]
    for N in Ns:
        t = TWO_PI*(N+p)**2; u = t/TWO_PI
        parity = -1.0 if N % 2 == 0 else 1.0
        n = np.arange(1, N+1, dtype=np.float64)
        ph = float(H.theta(t)) - t*np.log(n)
        ms = 2.0*float(np.sum(n**-0.5*np.cos(ph)))
        ze = zref(t, 'zeta')
        xs.append(1.0/(N+p)); ys.append(parity*float(ze-ms)*u**0.25)
    x=np.array(xs); y=np.array(ys)
    A=np.vander(x,k); sol,*_=np.linalg.lstsq(A,y,rcond=None)
    r = y - A@sol
    print('Ns=%-28s k=%d  maxresid=%.3e  C0=%.10f C1=%.10f' % (str(Ns), k, np.max(np.abs(r)), sol[-1], sol[-2]))
