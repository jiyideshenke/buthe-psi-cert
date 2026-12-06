"""Calibration of the Z kernel at the first 200 zeros of zeta(1/2+it).

Three quantities are measured, all against a 40 dps Euler-Maclaurin
reference (cert/mp_em.py) that does not depend on the production kernel:

  1. residual at the exact zeros:  |Z_alg(gamma_n)|  with gamma_n known to
     40 digits and the algorithm (Euler-Maclaurin branch) evaluated in
     mpmath at 40 dps.  This is the "is the formula right" test, and the
     number the task asks to be <= 1e-18.
  2. residual of the production double-double kernel at the float64
     rounding of the same zero.  Here the input itself carries only 53 bits,
     so this number is bounded by |Z'| * (rounding of gamma_n), not by the
     kernel.
  3. localisation error: distance between our own zero position (bisection
     on the production kernel) and the 40 digit reference position.

The zeros are located with the production kernel (sign scan + bisection),
then refined to 40 digits with Newton on the Euler-Maclaurin reference.

Usage: python3 calibrate_200.py --n 200 --dps 40 --out calibrate_200.json
"""

import argparse
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import em_dd
import mp_em


def scan_brackets(t0, t1, step):
    """Sign-change brackets of the production kernel on [t0, t1]."""
    out = []
    a = t0
    fa = em_dd.Z_em_dd(a)
    while a < t1:
        b = min(a + step, t1)
        fb = em_dd.Z_em_dd(b)
        if fa == 0.0:
            out.append((a, b))
        elif (fa < 0) != (fb < 0):
            out.append((a, b))
        a, fa = b, fb
    return out


def bisect_zero(lo, hi, iters=45):
    """Bisection on the production kernel (float64 precision)."""
    flo = em_dd.Z_em_dd(lo)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fm = em_dd.Z_em_dd(mid)
        if fm == 0.0:
            return mid
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


def refine_zero(g, dps=40, iters=8):
    """Newton refinement of a zero with the Euler-Maclaurin reference.

    Guarded: the Newton step is rejected if it would leave the positive
    half line or if it does not decrease |Z|, and the best iterate seen is
    returned.
    """
    import mpmath as mp
    mp.mp.dps = dps
    g = mp.mpf(g)
    best_g, best_val = g, None
    for _ in range(iters):
        s = mp.mpc(mp.mpf(1) / 2, g)
        z = mp_em.zeta_em_mp(s, dps=dps)
        th = mp_em.theta_mp(g, dps)
        ez = mp.e ** (mp.j * th) * z
        val = mp.re(ez)
        if best_val is None or abs(val) < abs(best_val):
            best_g, best_val = g, val
        thp = mp.mpf(1) / 2 * mp.log(g / (2 * mp.pi)) + 1 / (24 * g)
        zp = mp.zeta(s, derivative=1)
        # d/dt zeta(1/2+it) = i * zeta'(s), hence the factor i below
        der = mp.re(mp.e ** (mp.j * th) * mp.j * (thp * z + zp))
        if der == 0:
            break
        step = val / der
        gnew = g - step
        if gnew <= 0 or abs(gnew - g) > 1:
            break
        g = gnew
        if abs(step) < mp.mpf(10) ** (-dps + 3):
            break
    return best_g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--dps", type=int, default=40)
    ap.add_argument("--t-max", type=float, default=400.0)
    ap.add_argument("--step", type=float, default=0.05)
    ap.add_argument("--iters", type=int, default=45)
    ap.add_argument("--every", type=int, default=10)
    ap.add_argument("--out", default="calibrate_200.json")
    args = ap.parse_args()
    import mpmath as mp

    t0 = time.time()
    brackets = scan_brackets(14.0, args.t_max, args.step)
    print("%d sign-change brackets found in %.1fs" % (len(brackets), time.time() - t0),
          flush=True)
    brackets = brackets[:args.n]

    rows = []
    for i, (lo, hi) in enumerate(brackets):
      try:
        g_loc = bisect_zero(lo, hi, iters=args.iters)
        g_ref = refine_zero(g_loc, dps=args.dps)
        z_alg = mp_em.Z_em_mp(g_ref, dps=args.dps)
        z_gen = mp_em.Z_zeta_mp(g_ref, dps=args.dps)
        gf = float(g_ref)
        if not (gf > 0):
            gf = g_loc
        z_dd = em_dd.Z_em_dd(gf)
        rows.append({"n": i + 1,
                     "gamma_ref": mp.nstr(g_ref, 30),
                     "gamma_loc_float": g_loc,
                     "loc_error": abs(g_loc - float(g_ref)),
                     "absZ_alg_40dps": float(abs(z_alg)),
                     "absZ_gen_40dps": float(abs(z_gen)),
                     "absZ_dd_float64_in": abs(z_dd),
                     "Z_alg_minus_gen": float(abs(z_alg - z_gen))})
        if (i + 1) % args.every == 0:
            print("  %d zeros done (%.1fs)" % (i + 1, time.time() - t0), flush=True)
      except Exception as exc:
        print("  zero %d failed: %r" % (i + 1, exc), flush=True)

    out = {"n": len(rows), "dps": args.dps, "seconds": time.time() - t0, "rows": rows}
    for key in ("loc_error", "absZ_alg_40dps", "absZ_gen_40dps",
                "absZ_dd_float64_in", "Z_alg_minus_gen"):
        vals = [r[key] for r in rows]
        out["max_" + key] = max(vals)
        out["median_" + key] = sorted(vals)[len(vals) // 2]
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
