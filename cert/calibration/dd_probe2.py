# -*- coding: utf-8 -*-
import sys, os, time, json, math
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import rs_dd_full as F
print('imported', flush=True)
t0=time.time()
z = F.mp_Z(14.134725141734695)
print('mp_Z: %.3fs -> %r' % (time.time()-t0, z), flush=True)
t0=time.time()
import hl_closed_form as H
print('imported hl_closed_form: %.3fs' % (time.time()-t0), flush=True)
tab = json.load(open(r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert\hl_closed_table.json', encoding='utf-8'))
grid = np.array(tab['grid']); C = np.array(tab['C'])
t0=time.time()
c = H.correction(np.array([14.134725141734695]), grid, C)
print('correction: %.3fs -> %r' % (time.time()-t0, float(c[0])), flush=True)
t0=time.time()
z2 = F.Z_dd_full(14.134725141734695, correction=float(c[0]))
print('Z_dd_full with corr: %.3fs -> %r' % (time.time()-t0, z2), flush=True)
print('|Z - ref| = %.4e' % abs(float(z2) - z), flush=True)
