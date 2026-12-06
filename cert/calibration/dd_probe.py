# -*- coding: utf-8 -*-
import sys, os, time, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
print('importing...', flush=True)
import rs_double_double as D
print('imported', flush=True)

t0=time.time()
h,l = D.dd_log(np.array(14.134725141734695), np.array(0.0))
print('dd_log scalar: %.3fs -> %r' % (time.time()-t0, float(h)), flush=True)

t0=time.time()
h,l = D.dd_log(np.arange(1,9.0), np.zeros(8))
print('dd_log array8: %.3fs' % (time.time()-t0), flush=True)

import rs_dd_full as F
print('imported rs_dd_full', flush=True)
t0=time.time()
c = F.dd_cos_sin(np.array([1.0,2.0,3.0]), np.array([0.0,0.0,0.0]))
print('dd_cos_sin: %.3fs' % (time.time()-t0), flush=True)
t0=time.time()
w = F.dd_sqrt(np.arange(1,9.0))
print('dd_sqrt: %.3fs' % (time.time()-t0), flush=True)
t0=time.time()
z = F.Z_dd_full(14.134725141734695)
print('Z_dd_full: %.3fs -> %r' % (time.time()-t0, z), flush=True)
