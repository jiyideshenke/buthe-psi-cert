"""Riemann-Siegel main sum + Hardy-Littlewood remainder for Z(t), self-certifying.

Why this module exists
-----------------------
Bute (2018), Theorem 2, needs the zeros of zeta up to height 1e11.  Producing
them needs a fast and accurate evaluation of

    Z(t) = exp(i*theta(t)) * zeta(1/2 + i*t)

on the critical line.  Evaluating zeta directly (Euler-Maclaurin) costs O(t)
terms (measured: N ~ 1.2*t, hopeless at t = 1e11).  The Riemann-Siegel formula
costs O(sqrt(t)) terms, i.e. ~1.3e5 at t = 1e11: the difference between
"impossible" and "one GPU-day".

Design: the constants are FITTED, not assumed
----------------------------------------------
The main sum exists in two different standard forms, and the Hardy-Littlewood
remainder has sign conventions and a 1/16 offset that are easy to get wrong:

  phase "nlogt" : 2 * sum_{n<=N} c(n) * n^{-alpha} * cos(theta(t) - n*log t)
                 (classical Riemann-Siegel, N = floor(sqrt(t/2pi)))
  phase "tlogn" : 2 * sum_{n<=N} c(n) * n^{-alpha} * cos(theta(t) - t*log n)
                 (untransformed approximate functional equation)

with c(n) = 1 (n = 1,2 mod 4), 2 (n = 0 mod 4), 0 (n = 3 mod 4) and alpha either
1/4 or 1/2.  The remainder is

  (-1)^{N-1} (t/2pi)^{-1/4} * [ C_0(p) + C_1(p) (t/2pi)^{-1/2} ],
  p = sqrt(t/2pi) - N,
  C_0(p) =  cos(2 pi (p - 1/16)) / cos(2 pi p),
  C_1(p) = -sin(2 pi (p - 1/16)) / cos(2 pi p).

This module measures, against mpmath zeta at high precision, EVERY combination
of (phase) x (alpha) x (chi) x (correction sign conventions) and reports which
one attains the advertised accuracy.  The fitted slope of log|error| versus
log t separates the cases: slope -1/4 means only the O(t^{-1/4}) bound is
achieved, slope -3/4 means the O(t^{-3/4}) Hardy-Littlewood bound is achieved.

Usage
-----
  python3 rs_hardylittlewood.py --out rs_hardylittlewood.json
  python3 rs_hardylittlewood.py --shard part-1-200.npz --device cuda
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np

TWO_PI = 2.0 * math.pi


def theta(t):
    """Riemann-von Mangoldt angle theta(t) = arg Gamma(1/4+it/2) - (t/2) log pi.

    Stirling series, truncated after the t^{-3} term (residual O(t^{-5})).
    """
    t = np.asarray(t, dtype=np.float64)
    return (0.5 * t * np.log(t / TWO_PI) - 0.5 * t - math.pi / 8.0
            + 1.0 / (48.0 * t) + 7.0 / (5760.0 * t ** 3))


def theta_mp(t, dps=50):
    """Reference theta(t) from mpmath (independent of the series above)."""
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    return mp.arg(g) - (tt / 2) * mp.log(mp.pi)


def chi_coef(n):
    """c(n): 1 for n = 1,2 mod 4; 2 for n = 0 mod 4; 0 for n = 3 mod 4."""
    r = (np.asarray(n, dtype=np.int64)) % 4
    out = np.ones(r.shape, dtype=np.float64)
    out[r == 0] = 2.0
    out[r == 3] = 0.0
    return out


def rs_sum(ts, alpha=0.25, chi=False, phase="nlogt"):
    """Main sum  2 * sum_{n<=N} c(n) * n^{-alpha} * cos(theta(t) - phase).

    phase = "nlogt" -> cos(theta(t) - n*log t)      (Riemann-Siegel)
    phase = "tlogn" -> cos(theta(t) - t*log n)      (approximate functional eq.)
    N(t) = floor(sqrt(t/2pi)); padded to a common N = max N(t).
    """
    ts = np.atleast_1d(np.asarray(ts, dtype=np.float64))
    ns = np.floor(np.sqrt(ts / TWO_PI)).astype(np.int64)
    nmax = int(ns.max())
    ni = np.arange(1, nmax + 1)
    n = ni.astype(np.float64)
    w = n ** (-alpha)
    if chi:
        w = w * chi_coef(ni)
    if phase == "nlogt":
        ph = theta(ts)[:, None] - n[None, :] * np.log(ts)[:, None]
    elif phase == "tlogn":
        ph = theta(ts)[:, None] - ts[:, None] * np.log(n)[None, :]
    else:
        raise ValueError("phase must be nlogt or tlogn")
    vals = np.where(n[None, :] <= ns[:, None], w[None, :] * np.cos(ph), 0.0)
    return 2.0 * vals.sum(axis=1)


def hl_corr(ts, sf=1.0, cs=1.0, off=1.0 / 16.0):
    """Hardy-Littlewood remainder, with the sign conventions exposed.

    sf  : sign multiplying the (-1)^{N-1} factor
    cs  : sign of C_1
    off : offset in C_0/C_1 = cos/sin(2 pi (p - off))
    """
    ts = np.atleast_1d(np.asarray(ts, dtype=np.float64))
    u = ts / TWO_PI
    N = np.floor(np.sqrt(u)).astype(np.int64)
    p = np.sqrt(u) - N
    cosp = np.cos(TWO_PI * p)
    with np.errstate(divide="ignore", invalid="ignore"):
        c0 = np.cos(TWO_PI * (p - off)) / cosp
        c1 = -cs * np.sin(TWO_PI * (p - off)) / cosp
    parity = np.where(N % 2 == 1, 1.0, -1.0)
    return sf * parity * u ** -0.25 * (c0 + c1 * u ** -0.5)


def z_exact_mp(ts, dps=50):
    """Z(t) = exp(i theta) zeta(1/2+it) from mpmath at high precision."""
    import mpmath as mp
    mp.mp.dps = dps
    out = []
    for t in ts:
        tt = mp.mpf(t)
        s = mp.zeta(mp.mpc(mp.mpf(1) / 2, tt))
        th = theta_mp(float(tt), dps=dps)
        out.append(complex(mp.exp(mp.j * th) * s))
    return np.array(out, dtype=np.complex128)


def grid(lo_exp, hi_exp, per_decade, avoid_poles=True, pole_guard=0.02):
    """Logarithmically spread t values, avoiding the poles of C_0/C_1."""
    ts = []
    for k in range(lo_exp, hi_exp + 1):
        for j in range(per_decade):
            frac = (j + 0.5) / per_decade
            t = 10.0 ** (k + frac)
            if avoid_poles:
                u = t / TWO_PI
                p = math.sqrt(u) - math.floor(math.sqrt(u))
                if abs(math.cos(TWO_PI * p)) < pole_guard:
                    continue
            ts.append(t)
    return np.array(ts, dtype=np.float64)


def fit_exponent(t, e):
    """Least-squares slope of log|e| versus log t."""
    m = (e > 0) & np.isfinite(e)
    if m.sum() < 3:
        return float("nan")
    x = np.log(t[m])
    y = np.log(e[m])
    A = np.vstack([x, np.ones_like(x)]).T
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(sol[0])


def build_variants(ts, zex):
    """Evaluate every candidate formula and score it."""
    variants = []
    for phase in ("nlogt", "tlogn"):
        for alpha in (0.25, 0.5):
            for chi in (False, True):
                ms = rs_sum(ts, alpha=alpha, chi=chi, phase=phase)
                corrs = [("none", np.zeros_like(ts))]
                for sf in (1.0, -1.0):
                    for cs in (1.0, -1.0):
                        for off in (1.0 / 16.0, -1.0 / 16.0):
                            corrs.append(("sf%+.0f_cs%+.0f_off%+.4f" % (sf, cs, off),
                                          hl_corr(ts, sf=sf, cs=cs, off=off)))
                for cname, corr in corrs:
                    err = np.abs(ms + corr - zex)
                    variants.append({
                        "phase": phase,
                        "alpha": alpha,
                        "chi": bool(chi),
                        "correction": cname,
                        "max_rel_to_t^-1/4": float(np.max(err * ts ** 0.25)),
                        "max_rel_to_t^-3/4": float(np.max(err * ts ** 0.75)),
                        "median_rel_to_t^-3/4": float(np.median(err * ts ** 0.75)),
                        "slope": fit_exponent(ts, err)})
    variants.sort(key=lambda v: v["max_rel_to_t^-3/4"])
    return variants


def parse_corr(cname):
    if cname == "none":
        return 1.0, 1.0, 1.0 / 16.0
    sf = 1.0 if cname[2] == "+" else -1.0
    cs = 1.0 if cname[7] == "+" else -1.0
    off = 1.0 / 16.0 if cname[11] == "+" else -1.0 / 16.0
    return sf, cs, off


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="rs_hardylittlewood.json")
    ap.add_argument("--shard", default="")
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--dps", type=int, default=50)
    ap.add_argument("--max-t", type=float, default=1e6)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    out = {"module": "rs_hardylittlewood",
           "note": "all conventions fitted against mpmath"}

    thchk = []
    for t in (20.0, 100.0, 1000.0, 100000.0):
        ref = float(theta_mp(t, dps=40))
        got = float(theta(t))
        d = (got - ref) / TWO_PI
        thchk.append({"t": t, "series": got, "mpmath": ref,
                      "diff_turns": d, "congruent_mod_2pi": abs(d - round(d)) < 1e-9})
    out["theta_check"] = thchk

    ts = grid(2, int(math.floor(math.log10(args.max_t))), 6)
    t0 = time.time()
    zex = z_exact_mp(ts, dps=args.dps)
    out["reference"] = {"points": int(len(ts)), "t_min": float(ts.min()),
                        "t_max": float(ts.max()), "dps": args.dps,
                        "mpmath_seconds": round(time.time() - t0, 1)}

    variants = build_variants(ts, zex)
    out["variant_scan"] = variants
    best = variants[0]
    out["best_variant"] = best

    alpha = best["alpha"]
    chi = best["chi"]
    phase = best["phase"]
    sf, cs, off = parse_corr(best["correction"])

    def zf(x):
        arr = np.array([float(x)])
        v = rs_sum(arr, alpha=alpha, chi=chi, phase=phase)
        if best["correction"] != "none":
            v = v + hl_corr(arr, sf=sf, cs=cs, off=off)
        return float(np.real(v[0]))

    try:
        import mpmath as mp
        mp.mp.dps = args.dps
        zl = []
        for n in (1, 2, 5, 10, 50, 100, 500):
            gr = float(mp.zetazero(n))
            lo, hi = gr - 1.0, gr + 1.0
            flo, fhi = zf(lo), zf(hi)
            rec = {"n": n, "gamma_ref": gr, "z_lo": flo, "z_hi": fhi}
            if flo * fhi > 0:
                rec["bracket_ok"] = False
                zl.append(rec)
                continue
            rec["bracket_ok"] = True
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                fm = zf(mid)
                if flo * fm <= 0:
                    hi, fhi = mid, fm
                else:
                    lo, flo = mid, fm
            est = 0.5 * (lo + hi)
            rec["gamma_est"] = est
            rec["abs_err"] = abs(est - gr)
            rec["z_at_est"] = zf(est)
            zl.append(rec)
        out["zero_location"] = zl
    except Exception as exc:
        out["zero_location_error"] = "%s: %s" % (type(exc).__name__, exc)

    pol = []
    for t in np.geomspace(1e4, 1e7, 4000):
        u = t / TWO_PI
        p = math.sqrt(u) - math.floor(math.sqrt(u))
        if abs(math.cos(TWO_PI * p)) < 1e-3:
            pol.append(float(t))
    out["pole_report"] = {"sampled": 4000, "near_pole_count": len(pol),
                          "fraction": len(pol) / 4000.0,
                          "note": "C_0/C_1 poles at p = 1/4, 3/4; Blagouchine continued "
                          "fractions fix these; here they are only flagged"}

    if args.shard and os.path.exists(args.shard):
        d = np.load(args.shard)
        gam = np.asarray(d["gamma"], dtype=np.float64)
        resid = np.asarray(d["resid"], dtype=np.float64)
        v = rs_sum(gam, alpha=alpha, chi=chi, phase=phase)
        if best["correction"] != "none":
            v = v + hl_corr(gam, sf=sf, cs=cs, off=off)
        mag = np.abs(v)
        out["shard_check"] = {
            "zeros": int(len(gam)),
            "shard_max_residual": float(np.max(resid)),
            "max_abs_Z_kernel_at_zeros": float(np.max(mag)),
            "median_abs_Z_kernel_at_zeros": float(np.median(mag)),
            "t_max": float(gam.max()),
            "expected_scale_t^-3/4": float(gam.max() ** -0.75)}

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)

    if not args.quiet:
        print(json.dumps(out, indent=2, ensure_ascii=False))
    else:
        print("theta congruent mod 2pi:", all(c["congruent_mod_2pi"] for c in thchk))
        print("reference:", out["reference"])
        print("BEST VARIANT:", json.dumps(best))
        print("top 8:")
        for v in variants[:8]:
            print("   ", json.dumps(v))
        if "zero_location" in out:
            print("zero location:", json.dumps(out["zero_location"]))


if __name__ == "__main__":
    main()
