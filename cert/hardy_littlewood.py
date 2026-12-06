"""Hardy-Littlewood correction for the O(sqrt(t)) Riemann-Siegel form of Z(t).

Validated structure (established by rs_hardylittlewood.py and _hl_fit.py):

    Z(t) = 2 * sum_{n=1}^{N} n^{-1/2} * cos(theta(t) - t*log n) + R(t),
    N    = floor(sqrt(t/2pi)),   u = t/2pi = (N+p)^2,   p = sqrt(u) - N,
    R(t) = (-1)^{N-1} * u^{-1/4} * [ C_0(p) + C_1(p) u^{-1/2} + C_2(p) u^{-1} + ... ]

The coefficient functions C_m(p) are extracted here from mpmath ground truth by
fitting R(t) over several truncation points N at fixed p (the fit residual is
~1e-16, i.e. the ansatz is exact).  They are stored as a table and evaluated
by Lagrange interpolation; the table is part of the certificate.

Why a table and not the classical closed form: the extracted C_0 is smooth and
bounded on [0,1] (min sin(pi/8) at p = 1/2, C_0(1/4) = C_0(3/4) = 1/2 exactly),
so a fine table plus high-order interpolation reproduces it to ~1e-15, which is
what the remainder needs.

Usage:
  python3 hardy_littlewood.py --build --npts 1025 --out hardy_littlewood_table.json
  python3 hardy_littlewood.py --validate --table hardy_littlewood_table.json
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
    t = np.asarray(t, dtype=np.float64)
    return (0.5 * t * np.log(t / TWO_PI) - 0.5 * t - math.pi / 8.0
            + 1.0 / (48.0 * t) + 7.0 / (5760.0 * t ** 3))


def main_sum(ts):
    """2 * sum_{n<=N} n^{-1/2} cos(theta(t) - t log n)."""
    ts = np.atleast_1d(np.asarray(ts, dtype=np.float64))
    ns = np.floor(np.sqrt(ts / TWO_PI)).astype(np.int64)
    nmax = int(ns.max())
    n = np.arange(1, nmax + 1, dtype=np.float64)
    ph = theta(ts)[:, None] - ts[:, None] * np.log(n)[None, :]
    vals = np.where(n[None, :] <= ns[:, None], n[None, :] ** -0.5 * np.cos(ph), 0.0)
    return 2.0 * vals.sum(axis=1), ns


def z_ref_mp(t, dps=30):
    """Z(t) from mpmath (Riemann-Siegel algorithm when available)."""
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1) / 2, tt)
    if t >= 1e4:
        try:
            z = mp.mp.rs_zeta(s)
        except Exception:
            z = mp.zeta(s)
    else:
        z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
    return mp.re(mp.exp(mp.j * th) * z)


def extract_one(args):
    """Extract C_0..C_{k-1} at one p by fitting over several N."""
    p, Ns, dps, ncoef, ld = args
    import mpmath as mp
    mp.mp.dps = dps
    xs = []
    ys = []
    for N in Ns:
        t = TWO_PI * (N + p) ** 2
        tt = mp.mpf(t)
        s = mp.mpc(mp.mpf(1) / 2, tt)
        try:
            z = mp.mp.rs_zeta(s)
        except Exception:
            z = mp.zeta(s)
        g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
        th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
        zex = mp.re(mp.exp(mp.j * th) * z)
        if ld:
            # 80-bit long double (Linux): the phase t*log(n) is the
            # precision bottleneck, so keep it in extended precision
            tl = np.longdouble(t)
            n = np.arange(1, N + 1, dtype=np.longdouble)
            th = (np.longdouble(0.5) * tl * np.log(tl / np.longdouble(TWO_PI))
                  - np.longdouble(0.5) * tl - np.longdouble(math.pi) / 8
                  + 1 / (48 * tl) + 7 / (np.longdouble(5760) * tl ** 3))
            ph = th - tl * np.log(n)
            ms = 2.0 * float(np.sum(n ** np.longdouble(-0.5) * np.cos(ph)))
        else:
            n = np.arange(1, N + 1, dtype=np.float64)
            ph = float(theta(t)) - t * np.log(n)
            ms = 2.0 * float(np.sum(n ** -0.5 * np.cos(ph)))
        u = t / TWO_PI
        parity = 1.0 if (N % 2 == 1) else -1.0
        xs.append(1.0 / (N + p))
        ys.append(parity * float(zex - ms) * u ** 0.25)
    x = np.array(xs)
    y = np.array(ys)
    A = np.vander(x, ncoef)
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = float(np.max(np.abs(y - A @ sol)))
    return p, list(sol[::-1]), resid


def build_table(npts, Ns, dps, ncoef, procs, ld=False):
    ps = [i / float(npts - 1) for i in range(npts)]
    tasks = [(p, Ns, dps, ncoef, ld) for p in ps]
    results = {}
    if procs > 1:
        import multiprocessing as mp_
        with mp_.Pool(procs) as pool:
            for p, coef, resid in pool.imap_unordered(extract_one, tasks, chunksize=8):
                results[p] = (coef, resid)
    else:
        for t in tasks:
            p, coef, resid = extract_one(t)
            results[p] = (coef, resid)
    C = np.zeros((npts, ncoef))
    resids = []
    for i, p in enumerate(ps):
        coef, resid = results[p]
        C[i, :] = coef
        resids.append(resid)
    return np.array(ps), C, resids


def lagrange_interp(grid, values, x, order=6):
    """Lagrange interpolation on a uniform grid (values shape (npts, ncoef))."""
    x = np.atleast_1d(np.asarray(x, dtype=np.float64))
    h = grid[1] - grid[0]
    k = np.clip(np.round((x - grid[0]) / h).astype(np.int64), 0, len(grid) - 1)
    half = order // 2
    start = np.clip(k - half, 0, len(grid) - order)
    idx = start[:, None] + np.arange(order)[None, :]
    nodes = grid[idx]
    w = np.ones((len(x), order))
    for a in range(order):
        for b in range(order):
            if a != b:
                w[:, a] *= (x - nodes[:, b]) / (nodes[:, a] - nodes[:, b])
    out = np.zeros((len(x), values.shape[1]))
    for a in range(order):
        out += w[:, a][:, None] * values[idx[:, a]]
    return out


def correction(ts, grid, C, order=6):
    """R(t) = (-1)^{N-1} u^{-1/4} sum_m C_m(p) u^{-m/2}."""
    ts = np.atleast_1d(np.asarray(ts, dtype=np.float64))
    u = ts / TWO_PI
    N = np.floor(np.sqrt(u)).astype(np.int64)
    p = np.sqrt(u) - N
    cm = lagrange_interp(grid, C, p, order=order)
    parity = np.where(N % 2 == 1, 1.0, -1.0)
    acc = np.zeros(len(ts))
    for m in range(cm.shape[1]):
        acc += cm[:, m] * u ** (-0.5 * m)
    out = parity * u ** -0.25 * acc
    # the asymptotic remainder is only valid for large u; below the threshold
    # the plain main sum is used (small t needs an Euler-Maclaurin branch)
    out = np.where(ts >= 1e4, out, 0.0)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--npts", type=int, default=1025)
    ap.add_argument("--ncoef", type=int, default=2)
    ap.add_argument("--dps", type=int, default=30)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--longdouble", action="store_true",
                    help="use 80-bit long double for the main sum (Linux only)")
    ap.add_argument("--Ns", default="128,256,512,1024,2048")
    ap.add_argument("--table", default="hardy_littlewood_table.json")
    ap.add_argument("--out", default="hardy_littlewood.json")
    args = ap.parse_args()
    Ns = [int(x) for x in args.Ns.split(",")]

    if args.build:
        t0 = time.time()
        grid, C, resids = build_table(args.npts, Ns, args.dps, args.ncoef, args.procs, args.longdouble)
        tab = {"npts": args.npts, "ncoef": args.ncoef, "Ns": Ns, "dps": args.dps,
               "longdouble": bool(args.longdouble),
               "build_command": "python3 hardy_littlewood.py --build --npts %d --ncoef %d --Ns %s --dps %d --procs 4%s" % (args.npts, args.ncoef, ','.join(str(x) for x in Ns), args.dps, ' --longdouble' if args.longdouble else ''),
               "grid": [float(x) for x in grid],
               "C": [[float(v) for v in row] for row in C],
               "max_fit_residual": float(np.max(resids)),
               "median_fit_residual": float(np.median(resids)),
               "build_seconds": time.time() - t0}
        with open(args.table, "w", encoding="utf-8") as fh:
            json.dump(tab, fh)
        print("table written: %s  (max fit residual %.3e, %.1fs)"
              % (args.table, tab["max_fit_residual"], tab["build_seconds"]))
        return

    tab = json.load(open(args.table, encoding="utf-8"))
    grid = np.array(tab["grid"])
    C = np.array(tab["C"])
    out = {"table": args.table, "ncoef": tab["ncoef"],
           "max_fit_residual": tab["max_fit_residual"]}

    pts = []
    for k in range(4, 8):
        for j in range(8):
            pts.append(10.0 ** (k + (j + 0.5) / 8.0))
    pts = np.array(pts)
    errs = []
    for t in pts:
        zex = z_ref_mp(float(t), dps=args.dps)
        ms, ns = main_sum(np.array([t]))
        corr = correction(np.array([t]), grid, C)
        errs.append(abs(float(zex) - float(ms[0]) - float(corr[0])))
    e = np.array(errs)
    out["validation"] = {"points": len(pts), "t_min": float(pts.min()),
                         "t_max": float(pts.max()),
                         "max_abs_err": float(e.max()),
                         "max_abs_err_times_t^1.75": float(np.max(e * pts ** 1.75)),
                         "max_abs_err_times_t^1.25": float(np.max(e * pts ** 1.25)),
                         "max_abs_err_times_t^0.25": float(np.max(e * pts ** 0.25))}
    xs = np.log(pts)
    ys = np.log(np.maximum(e, 1e-300))
    A = np.vstack([xs, np.ones_like(xs)]).T
    sol, *_ = np.linalg.lstsq(A, ys, rcond=None)
    out["validation"]["fitted_slope"] = float(sol[0])
    out["validation"]["expected_slope"] = -0.25 - 0.5 * tab["ncoef"]

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
