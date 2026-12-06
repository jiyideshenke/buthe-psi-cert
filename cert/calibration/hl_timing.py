# -*- coding: utf-8 -*-
import sys, time, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import hardy_littlewood as H

for t in (115.47819846894582, 316.22776601683796, 1000.0, 10000.0, 31623.7766, 100000.0):
    t0=time.time()
    z = H.z_ref_mp(float(t), dps=30)
    t1=time.time()
    ms, ns = H.main_sum(np.array([t]))
    t2=time.time()
    print('t=%12.5f  zref=%.3fs  main=%.3fs  z=%.12g' % (t, t1-t0, t2-t1, float(z)), flush=True)
