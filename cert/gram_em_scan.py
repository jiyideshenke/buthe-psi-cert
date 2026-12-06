"""Gram-point scan for the zeros below t = 1e4, using the double-double
Euler-Maclaurin branch (cert/em_dd.py).

The production scanner (cert/gpu_gram_block.py) evaluates Z with the
Riemann-Siegel main sum, which is only valid for t >= ~1e4; below that the
Euler-Maclaurin branch must be used.  This script therefore produces the
zero list for 14 <= t <= 1e4 that the psi_{c,eps} validation needs
(the explicit formula sums over *all* zeros, and the Logan kernel does not
vanish for small ordinates).

Method: evaluate Z at the Gram points g_n (theta(g_n) = n pi); a sign change
between consecutive Gram points means an odd number of zeros in that block
(Gram's law), which is then resolved by a sub-scan and bisection.

Usage:  python3 gram_em_scan.py --T 10000 --out gram_em_1e4.json
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import em_dd

TWO_PI = 2.0 * math.pi


def theta_np(t):
    t = np.asarray(t, dtype=np.float64)
    return (0.5 * t * np.log(t / TWO_PI) - 0.5 * t - math.pi / 8.0
            + 1.0 / (48.0 * t) + 7.0 / (5760.0 * t ** 3))


def dtheta_np(t):
    t = np.asarray(t, dtype=np.float64)
    return 0.5 * np.log(t / TWO_PI) + 1.0 / (24.0 * t)


def gram_points(T):
    gs = []
    g = 17.8455995806628602915
    n = 1
    while True:
        for _ in range(2):
            g = g - (float(theta_np(g)) - n * math.pi) / float(dtheta_np(g))
        gs.append(g)
        g = g + math.pi / float(dtheta_np(g))
        n += 1
        if g > T:
            break
    return gs


def z_em(t, nterms=None):
    if nterms is None:
        nterms = max(200, int(0.7 * t) + 30)
    return em_dd.Z_em_dd(t, N=nterms)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=1e4)
    ap.add_argument("--sub", type=int, default=8)
    ap.add_argument("--out", default="gram_em_1e4.json")
    args = ap.parse_args()

    t0 = time.time()
    gs = gram_points(args.T)
    print("gram points: %d" % len(gs), flush=True)

    zeros = []
    prev_g = gs[0]
    prev_v = z_em(prev_g)
    nblocks = 0
    for g in gs[1:]:
        v = z_em(g)
        if (v < 0) != (prev_v < 0):
            nblocks += 1
            # sub-scan inside the block
            lo, flo = prev_g, prev_v
            xs = np.linspace(prev_g, g, args.sub + 1)[1:]
            for x in xs:
                fx = z_em(float(x))
                if (fx < 0) != (flo < 0):
                    a, b, fa = lo, float(x), flo
                    for _ in range(60):
                        m = 0.5 * (a + b)
                        fm = z_em(m)
                        if fm == 0.0:
                            a = b = m
                            break
                        if (fm < 0) == (fa < 0):
                            a, fa = m, fm
                        else:
                            b = m
                    zeros.append(0.5 * (a + b))
                    lo, flo = float(x), fx
        prev_g, prev_v = g, v
    print("odd blocks: %d, zeros: %d (%.1fs)" % (nblocks, len(zeros), time.time() - t0),
          flush=True)

    zeros = sorted(zeros)
    out = {"T": args.T, "zeros_found": len(zeros), "odd_blocks": nblocks,
           "seconds": time.time() - t0,
           "zeros": zeros}
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh)
    np.save(os.path.splitext(args.out)[0] + "_zeros.npy", np.array(zeros))
    if zeros:
        print("first 5: %s" % ["%.12f" % z for z in zeros[:5]])
        print("last  5: %s" % ["%.12f" % z for z in zeros[-5:]])


if __name__ == "__main__":
    main()
