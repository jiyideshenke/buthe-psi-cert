"""Independent validation of a zero shard: mpmath zetazero as oracle + residual audit."""
import json, sys
import numpy as np
import mpmath as mp

TOL_RESID = 1e-12


def main():
    path = sys.argv[1]
    lo = int(sys.argv[2])
    hi = int(sys.argv[3])
    d = np.load(path)
    gam = d["gamma"]
    stp = d["step"]
    res = d["resid"] if "resid" in d.files else np.zeros_like(gam)
    mp.mp.dps = 30
    print("file:", path)
    print("keys:", list(d.keys()))
    print("count:", gam.size, "expected:", hi - lo + 1)
    print("strictly increasing:", bool(np.all(np.diff(gam) > 0)))
    print("max step:", float(np.max(stp)))
    print("max |zeta| residual:", float(np.max(res)), "| median:", float(np.median(res)))
    bad = np.nonzero(res > TOL_RESID)[0]
    print("entries with residual > 1e-12:", bad.size, (bad[:10] + lo).tolist())
    def zheight(n):
        zz = mp.zetazero(n)
        a, b = abs(mp.re(zz)), abs(mp.im(zz))
        return float(a if a > b else b)
    oracle = np.array([zheight(n) for n in range(lo, hi + 1)], dtype=np.float64)
    if oracle.size == gam.size:
        dlt = np.abs(gam - oracle)
        print("worst |dgamma| vs mpmath.zetazero oracle:", "%.3e" % float(np.max(dlt)))
        off = np.nonzero(dlt > 1e-9)[0]
        print("entries differing from oracle > 1e-9:", off.size, (off[:10] + lo).tolist())
    else:
        print("oracle length mismatch")


if __name__ == "__main__":
    main()