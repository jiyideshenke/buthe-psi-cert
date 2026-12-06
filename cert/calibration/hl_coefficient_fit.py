# -*- coding: utf-8 -*-
import sys, math, json, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import rs_hardylittlewood as R

TWO_PI = 2*math.pi
mp.mp.dps = 30

def z_ref(t):
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1)/2, tt)
    try:
        z = mp.rs_zeta(s)
    except Exception:
        z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1)/4, tt/2))
    th = mp.arg(g) - (tt/2)*mp.log(mp.pi)
    return mp.re(mp.exp(mp.j*th)*z)

def main_sum(t):
    N = int(math.floor(math.sqrt(t/TWO_PI)))
    n = np.arange(1, N+1, dtype=np.float64)
    ph = R.theta(t) - t*np.log(n)
    return 2.0*float(np.sum(n**-0.5*np.cos(ph))), N

t0=time.time()
print('timing z_ref(40000) ...', flush=True)
v = z_ref(40000.0)
print('  value=%.10g  %.2fs' % (v, time.time()-t0), flush=True)

pgrid = [round(0.025*i, 4) for i in range(1, 40)]
Nlist = [16, 32, 64, 128]
data = {}
for p in pgrid:
    row = []
    for N in Nlist:
        t = TWO_PI*(N+p)**2
        zex = z_ref(t)
        ms, Nn = main_sum(t)
        u = t/TWO_PI
        parity = 1.0 if (Nn % 2 == 1) else -1.0
        chat = parity*float(zex - ms)*u**0.25
        row.append((1.0/(N+p), chat))
    x = np.array([r[0] for r in row]); yv = np.array([r[1] for r in row])
    deg = min(3, len(x)-1)
    sol, *_ = np.linalg.lstsq(np.vander(x, deg+1), yv, rcond=None)
    coef = list(sol[::-1])
    pred = np.vander(x, deg+1) @ sol
    data[p] = {'C0': coef[0], 'C1': coef[1] if len(coef)>1 else 0.0,
                'C2': coef[2] if len(coef)>2 else 0.0,
                'fit_resid': float(np.max(np.abs(yv-pred))),
                'raw': [[float(a), float(b)] for a,b in row]}
print('done extraction in %.1fs' % (time.time()-t0), flush=True)

print('%-8s %-14s %-14s %-14s %-12s' % ('p','C0','C1','C2','fit_resid'))
for p in pgrid:
    d = data[p]
    print('%-8.4f %-14.8f %-14.8f %-14.8f %-12.3e' % (p, d['C0'], d['C1'], d['C2'], d['fit_resid']))

c0 = np.array([data[p]['C0'] for p in pgrid])
print()
print('C0 range: [%.6f, %.6f]  min at p=%.4f' % (c0.min(), c0.max(), pgrid[int(np.argmin(c0))]))
sym = []
for p in pgrid:
    q = round(1-p, 4)
    if q in data:
        sym.append((p, data[p]['C0'], data[q]['C0'], abs(data[p]['C0']-data[q]['C0'])))
print('symmetry check C0(p) vs C0(1-p):')
for p,a,b,d in sym[:8]:
    print('   p=%.4f  C0=%.8f  C0(1-p)=%.8f  diff=%.2e' % (p,a,b,d))
json.dump({'pgrid': pgrid, 'data': {str(k): v for k,v in data.items()}},
          open(r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\_hl_coeffs.json','w'), indent=1)
