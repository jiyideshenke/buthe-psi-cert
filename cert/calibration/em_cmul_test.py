# -*- coding: utf-8 -*-
import sys, os, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import mpmath as mp
import em_dd as E

mp.mp.dps = 50
z1 = mp.mpc(mp.mpf('0.5'), mp.mpf('396.38'))
z2 = mp.mpc(mp.mpf('7.3e-6'), mp.mpf('-3.1e-5'))

print('--- cmul (single complex pair) ---')
rh, rl, ih, il = E.cmul(0.5, 0.0, 396.38, 0.0, mp.mpf('7.3e-6'), 0.0, mp.mpf('-3.1e-5'), 0.0)
print('dd  = %r %+r' % (float(rh), float(ih)))
print('ref = %s' % mp.nstr(z1*z2, 12))

print('--- cmul with a dd real part (1e-20 scale) ---')
rh, rl, ih, il = E.cmul(mp.mpf('0.5'), mp.mpf('1e-20'), mp.mpf('396.38'), 0.0, mp.mpf('7.3e-6'), 0.0, mp.mpf('-3.1e-5'), 0.0)
print('dd  = %r %+r' % (float(rh), float(ih)))
print('ref = %s' % mp.nstr(z1*z2, 12))

print('--- the rising factorial step (s)*(s+0) ---')
a = mp.mpc(mp.mpf('0.5'), mp.mpf('396.38'))
nr_h, nr_l, ni_h, ni_l = E.cmul(mp.mpf('0.5'), 0.0, mp.mpf('396.38'), 0.0, mp.mpf('0.5'), 0.0, mp.mpf('396.38'), 0.0)
print('dd  = %r %+r' % (float(nr_h), float(ni_h)))
print('ref = %s' % mp.nstr(a*a, 12))
