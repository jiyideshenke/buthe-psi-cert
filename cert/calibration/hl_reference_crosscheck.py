# -*- coding: utf-8 -*-
import sys, math, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import hardy_littlewood as H

mp.mp.dps = 30
TWO_PI = 2*math.pi

def z_rs(t):
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.rs_zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

def z_em(t):
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

p = 0.3
print('%-6s %-12s %-20s %-20s %-14s %-14s' % ('N','t','Z_rs_zeta','Z_em(EM)','diff','Chat'))
for N in (16, 32, 64, 128, 256):
    t = TWO_PI*(N+p)**2
    t0=time.time()
    zr = z_rs(t)
    ze = z_em(t)
    ms, ns = H.main_sum(np.array([t]))
    u = t/TWO_PI
    parity = 1.0 if (N % 2 == 1) else -1.0
    chat = parity*float(ze - ms[0])*u**0.25
    chat2 = parity*float(zr - ms[0])*u**0.25
    print('%-6d %-12.6g %-20.12f %-20.12f %-14.3e %-14.8f (rs: %.8f) %.1fs'
          % (N, t, float(zr), float(ze), abs(float(zr)-float(ze)), chat, chat2, time.time()-t0))
