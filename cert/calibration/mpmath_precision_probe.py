# -*- coding: utf-8 -*-
import sys, math, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_double_double as D
import hardy_littlewood as H

def z_ref(t, dps):
    mp.mp.dps = dps
    tt = mp.mpf(t); s = mp.mpc(mp.mpf(1)/2, tt)
    z = mp.mp.rs_zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

for t in (1e9, 1e10, 1e11):
    t0=time.time()
    a = z_ref(t, 30)
    b = z_ref(t, 40)
    try:
        c = z_ref(t, 60)
    except Exception as e:
        c = float('nan')
    print('t=%.1e  |ref30-ref40|=%.3e  |ref40-ref60|=%.3e  (%.1fs)'
          % (t, abs(a-b), abs(b-c) if c==c else float('nan'), time.time()-t0), flush=True)

print()
print('--- summation error inside the dd kernel (Neumaier vs plain) ---')
for t in (1e9, 1e11):
    N = int(math.floor(math.sqrt(t/(2*math.pi))))
    n = np.arange(1, N+1, dtype=np.float64)
    hi, lo = D.theta_phase(t, n)
    c = np.cos(hi); s = np.sin(hi)
    terms = (n ** -0.5) * (c * (1 - 0.5*lo*lo) - s * lo)
    plain = 2.0*float(np.sum(terms))
    acc = 0.0; comp = 0.0
    for v in terms:
        tt2 = acc + v
        comp += (acc - tt2) + v if abs(acc) >= abs(v) else (v - tt2) + acc
        acc = tt2
    neumaier = 2.0*(acc + comp)
    print('t=%.1e  |plain-neumaier| = %.3e   (sum of |terms| = %.3e)'
          % (t, abs(plain-neumaier), 2*float(np.sum(np.abs(terms)))))
