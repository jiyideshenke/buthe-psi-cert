# -*- coding: utf-8 -*-
import sys, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_double_double as D

mp.mp.dps = 60
print('%-12s %-6s %-18s %-18s %-12s' % ('t','n','phi_dd','phi_ref(hp)','abs diff'))
for t in (1e6, 1e9, 1e11):
    n = np.array([1.0, 7.0, 12345.0], dtype=np.float64)
    hi, lo = D.theta_phase(t, n)
    phi_dd = hi + lo  # NOTE: printed rounded; the diagnostic below uses the pair
    tt = mp.mpf(t)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    for i in range(3):
        ref = th - tt*mp.log(mp.mpf(int(n[i])))
        d = float((hi[i] - ref) + lo[i])
        d = (d + math.pi) % (2*math.pi) - math.pi
        print('%-12.3g %-6.0f %-18.10f %-18.10f %-12.4e' % (t, n[i], phi_dd[i], float(ref), d))
    print('   float64 ulp of the phase magnitude: %.3e' % (abs(float(th))*2**-52))
