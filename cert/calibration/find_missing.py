# -*- coding: utf-8 -*-
import sys, os, json, time
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
import numpy as np
import mpmath as mp
from multiprocessing import Pool

CERT = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert'


def zetazero(n):
    mp.mp.dps = 30
    return float(mp.im(mp.mp.zetazero(n)))

if __name__ == '__main__':
    z = np.sort(np.load(os.path.join(CERT, 'gb_1e6_list_zeros.npy')))
    print('our zeros:', len(z), 'range', z[0], z[-1], flush=True)
    t0 = time.time()
    with Pool(6) as pool:
        ref = np.array(pool.map(zetazero, range(174600, 175000), chunksize=10))
    print('mpmath reference zeros: %d (%.1fs)' % (len(ref), time.time() - t0), flush=True)
    keep = ref >= 10000.0
    ref = ref[keep]
    print('reference window t in [%.3f, %.3f], %d zeros' % (ref[0], ref[-1], len(ref)))
    mask = (z >= ref[0] - 1.0) & (z <= ref[-1] + 1.0)
    ours = z[mask]
    print('our zeros in the same window:', len(ours))
    if len(ours) == 0:
        raise SystemExit('no overlap')
    idx = np.searchsorted(ours, ref)
    lo = np.clip(idx - 1, 0, len(ours) - 1)
    hi = np.clip(idx, 0, len(ours) - 1)
    best = np.minimum(np.abs(ours[lo] - ref), np.abs(ours[hi] - ref))
    miss = best > 1e-5
    print('reference zeros with NO matching sign change:', int(miss.sum()))
    print('max |dgamma| among matched: %.3e' % best[~miss].max())
    print()
    print('--- missing ones (n, gamma, nearest ours, gap) ---')
    for i in np.nonzero(miss)[0][:25]:
        j = int(np.argmin(np.abs(ours - ref[i])))
        print('   gamma=%.9f  nearest ours=%.9f  gap=%.3e' % (ref[i], ours[j], abs(ours[j] - ref[i])))
