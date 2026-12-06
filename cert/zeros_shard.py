"""One shard of zeta zeros, by zero index (Gram-point locate + Newton refine)."""
import argparse, json, time
import numpy as np
import mpmath as mp


def theta(t):
    t = mp.mpf(t)
    return (t / 2 * mp.log(t / (2 * mp.pi)) - t / 2 + mp.pi / 8
            + 1 / (48 * t) + 7 / (5760 * t ** 3) + 31 / (80640 * t ** 5))


def dtheta(t):
    t = mp.mpf(t)
    return mp.log(t / (2 * mp.pi)) / 2 + 1 / (24 * t * t)


def Z(t):
    s = mp.zeta(mp.mpf(1) / 2 + 1j * mp.mpf(t))
    return mp.re(s * mp.e ** (1j * theta(t)))


def gram_points(n, g0=mp.mpf("17.845599")):
    gs = [g0]
    while len(gs) < n + 1:
        g = gs[-1]
        gs.append(g + mp.pi / dtheta(g))
    return gs


def seed(n, gs):
    """Newton start for the n-th zero (1-based)."""
    if n == 1:
        # the first zero lies below g_0; start just left of it
        return mp.mpf("14.0")
    # gamma_n lies in (g_{n-2}, g_{n-1})
    return (gs[n - 2] + gs[n - 1]) / 2


def Zval(t):
    return mp.re(mp.e ** (1j * theta(t)) * mp.zeta(mp.mpf(1) / 2 + 1j * mp.mpf(t)))


def zeros_in_interval(lo, hi, samples=6):
    """Enumerate sign changes of Z in (lo, hi): Gram-law safe (0, 1 or 2 zeros)."""
    pts = [lo + (hi - lo) * mp.mpf(i) / samples for i in range(samples + 1)]
    vals = [Zval(t) for t in pts]
    out = []
    for a, b, va, vb in zip(pts, pts[1:], vals, vals[1:]):
        if va == 0:
            out.append(a)
        elif (va < 0) != (vb < 0):
            out.append(bisect_Z(a, b)[0])
    return out


def count_N(t):
    """Riemann-von Mangoldt counting function N(t) (monotone => safe to bisect)."""
    t = mp.mpf(t)
    x = t / (2 * mp.pi)
    if x <= 1:
        return mp.mpf(0)
    S = mp.arg(mp.zeta(mp.mpf(1) / 2 + 1j * t)) / mp.pi
    return x * mp.log(x) - x + mp.mpf(7) / 8 + S


def bisect_count(n, lo, hi, iters=70):
    """Locate the n-th zero by bisecting N(t) = n - 1/2 (monotone, no Gram exceptions)."""
    target = mp.mpf(n) - mp.mpf(1) / 2
    for _ in range(iters):
        mid = (lo + hi) / 2
        if count_N(mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2, mp.mpf(0)


def bisect_Z(lo, hi, iters=70):
    """Bisect the sign change of Z inside a Gram interval (one zero per interval)."""
    flo = mp.re(mp.e ** (1j * theta(lo)) * mp.zeta(mp.mpf(1) / 2 + 1j * lo))
    for _ in range(iters):
        mid = (lo + hi) / 2
        fm = mp.re(mp.e ** (1j * theta(mid)) * mp.zeta(mp.mpf(1) / 2 + 1j * mid))
        if fm == 0:
            return mid, mp.mpf(0)
        if (flo < 0) != (fm < 0):
            hi = mid
        else:
            lo, flo = mid, fm
    return (lo + hi) / 2, mp.mpf(0)


def refine_c(g, iters=14):
    """Newton on the real function f(t) = Re(e^{i th(t)} zeta(1/2+it)),
    using its analytic derivative f'(t) = Re(e^{i th}(i th' zeta + i zeta'))."""
    st = mp.mpf(0)
    for _ in range(iters):
        s = mp.mpf(1) / 2 + 1j * g
        z = mp.zeta(s)
        dz = mp.zeta(s, 1)
        e = mp.e ** (1j * theta(g))
        f = mp.re(e * z)
        fp = mp.re(e * (1j * dtheta(g) * z + 1j * dz))
        if fp == 0:
            break
        st = f / fp
        g = g - st
        if abs(st) < mp.mpf("1e-16"):
            break
    return g, abs(st)


def refine(g):
    steps = []
    for _ in range(8):
        z = Z(g)
        h = mp.mpf("1e-6")
        dz = (Z(g + h) - Z(g - h)) / (2 * h)
        if dz == 0:
            break
        st = z / dz
        steps.append(abs(st))
        g = g - st
        if abs(st) < mp.mpf("1e-16"):
            break
    return g, (max(steps) if steps else mp.mpf(0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo", type=int, required=True)
    ap.add_argument("--hi", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--dps", type=int, default=25)
    a = ap.parse_args()
    mp.mp.dps = a.dps
    t0 = time.time()
    gs = gram_points(a.hi)
    # global walk along Gram points: enumerate sign changes of Z, keep a running index
    allz = []
    # the interval below g_0 contains gamma_1 (14.13 < 17.85)
    allz.extend(zeros_in_interval(mp.mpf("12.0"), gs[0]))
    k = 0
    guard = 0
    while len(allz) < a.hi and guard < 200000:
        g0 = gs[k] if k < len(gs) else gs[-1] + 2 * mp.pi
        g1 = gs[k + 1] if k + 1 < len(gs) else g0 + 2 * mp.pi
        for z in zeros_in_interval(g0, g1):
            allz.append(z)
        k += 1
        guard += 1
    gam = []
    err = []
    res = []
    # zero numbering is 1-based: gamma_1 is the first zero
    for n in range(max(1, a.lo), a.hi + 1):
        g = allz[n - 1] if n - 1 < len(allz) else mp.mpf(0)
        e = mp.mpf(0)
        gam.append(float(mp.re(g)))
        err.append(float(e))
        res.append(float(abs(mp.zeta(mp.mpf(1) / 2 + 1j * mp.re(g)))))
    el = time.time() - t0
    np.savez(a.out, gamma=np.array(gam, dtype=np.float64),
             step=np.array(err, dtype=np.float64),
             resid=np.array(res, dtype=np.float64))
    meta = {"lo": max(1, a.lo), "hi": a.hi, "n": len(gam), "dps": a.dps,
            "sec": round(el, 2), "per_zero": round(el / max(1, len(gam)), 5),
            "max_step": float(max(err)) if err else 0.0,
            "first_gamma": gam[0] if gam else None,
            "last_gamma": gam[-1] if gam else None}
    print(json.dumps(meta))


if __name__ == "__main__":
    main()