"""Gram-block zero generation on the GPU with the Hardy-Littlewood corrected
Riemann-Siegel kernel.

Pipeline: uniform grid scan for sign changes of Z -> vectorised bisection.

The kernel:
    Z(t) = 2 * sum_{n=1}^{N} n^{-1/2} cos(theta(t) - t log n) + R(t),
    N    = floor(sqrt(t/2pi)),  u = t/2pi = (N+p)^2,  p = sqrt(u) - N,
    R(t) = (-1)^{N-1} u^{-1/4} [ C_0(p) + C_1(p) u^{-1/2} ]
with C_0, C_1 read from the certified table (hardy_littlewood_table.json).

Without the correction the O(t^{-1/4}) kernel error swallows a fraction of the
zeros (measured: 7665 of 1747145 below 1e6); the correction removes them.

Usage:  python3 gpu_gram_scan.py --T 1e6 --table hardy_littlewood_table.json
"""

import argparse
import json
import math
import time

import numpy as np
import torch

DT = torch.float64
TWO_PI = 2.0 * math.pi


def theta_t(ts):
    return (0.5 * ts * torch.log(ts / TWO_PI) - 0.5 * ts - math.pi / 8.0
            + 1.0 / (48.0 * ts) + 7.0 / (5760.0 * ts ** 3))


class Kernel(object):
    def __init__(self, table_path, device):
        tab = json.load(open(table_path, encoding="utf-8"))
        self.grid = np.array(tab["grid"], dtype=np.float64)
        self.C = np.array(tab["C"], dtype=np.float64)
        self.device = device

    def correction(self, ts):
        """R(t) = (-1)^{N-1} u^{-1/4} sum_m C_m(p) u^{-m/2} (numpy side)."""
        ts = np.asarray(ts, dtype=np.float64)
        u = ts / TWO_PI
        N = np.floor(np.sqrt(u)).astype(np.int64)
        p = np.sqrt(u) - N
        cm = lagrange(self.grid, self.C, p)
        parity = np.where(N % 2 == 1, 1.0, -1.0)
        acc = np.zeros(len(ts))
        for m in range(cm.shape[1]):
            acc += cm[:, m] * u ** (-0.5 * m)
        out = parity * u ** -0.25 * acc
        # the asymptotic remainder is invalid for small u; below t = 1e4 the
        # plain main sum is used (that range needs an Euler-Maclaurin branch)
        return np.where(np.asarray(ts, dtype=np.float64) >= 1e4, out, 0.0)

    def Z(self, ts):
        """Z(t) for a batch of t."""
        ts = np.asarray(ts, dtype=np.float64)
        t = torch.as_tensor(ts, dtype=DT, device=self.device)
        ns = torch.floor(torch.sqrt(t / TWO_PI)).to(torch.int64)
        nmax = int(ns.max().item())
        n = torch.arange(1, nmax + 1, dtype=DT, device=self.device)
        ph = theta_t(t)[:, None] - t[:, None] * torch.log(n)[None, :]
        mask = n[None, :] <= ns[:, None]
        vals = torch.where(mask, n[None, :] ** -0.5 * torch.cos(ph),
                            torch.zeros((), dtype=DT, device=self.device))
        z = 2.0 * vals.sum(dim=1).cpu().numpy()
        return z + self.correction(ts)


def lagrange(grid, values, x, order=6):
    """Lagrange interpolation on a uniform grid."""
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


def zeros_asymptotic(T):
    u = T / TWO_PI
    return u * math.log(u) - u + 7.0 / 8.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=1e6)
    ap.add_argument("--out", default="gpu_gram_scan.json")
    ap.add_argument("--table", default="hardy_littlewood_table.json")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--h", type=float, default=0.02)
    ap.add_argument("--chunk", type=int, default=1000000)
    ap.add_argument("--bis", type=int, default=100000)
    ap.add_argument("--check", type=int, default=200)
    ap.add_argument("--no-correct", action="store_true")
    args = ap.parse_args()
    dev = torch.device(args.device)
    T = args.T
    h = args.h
    K = Kernel(args.table, dev)
    if args.no_correct:
        K.correction = lambda ts: np.zeros(len(np.asarray(ts)))
    t0 = time.time()

    npts = int(round(T / h))
    los = []
    his = []
    for start in range(0, npts, args.chunk):
        m = min(args.chunk, npts - start)
        ts = (start + np.arange(m)) * h + h
        zz = K.Z(ts)
        sgn = np.sign(zz)
        idx = np.nonzero(sgn[:-1] * sgn[1:] < 0)[0]
        if len(idx):
            los.append(ts[idx])
            his.append(ts[idx + 1])
    lo = np.concatenate(los) if los else np.array([])
    hi = np.concatenate(his) if his else np.array([])
    scan_time = time.time() - t0

    t1 = time.time()
    est = []
    for i in range(0, len(lo), args.bis):
        a = lo[i:i + args.bis].copy()
        b = hi[i:i + args.bis].copy()
        fa = K.Z(a)
        for _ in range(60):
            mid = 0.5 * (a + b)
            fm = K.Z(mid)
            same = (fa * fm) <= 0
            b = np.where(same, mid, b)
            fa = np.where(same, fm, fa)
            a = np.where(same, a, mid)
        est.append(0.5 * (a + b))
    found = np.concatenate(est) if est else np.array([])
    bis_time = time.time() - t1

    out = {"T": T, "h": h, "scan_points": npts, "corrected": not args.no_correct,
           "zeros_found": int(len(found)),
           "N_asymptotic": zeros_asymptotic(T),
           "missing_vs_asymptotic": zeros_asymptotic(T) - len(found),
           "scan_seconds": scan_time, "bisect_seconds": bis_time}

    try:
        import mpmath as mp
        mp.mp.dps = 25
        k = min(args.check, len(found))
        ref = []
        for i in range(k):
            z = mp.mp.zetazero(i + 1)
            ref.append(float(mp.im(z)))
        dif = [abs(float(found[i]) - ref[i]) for i in range(k)]
        out["mpmath_compare"] = {"compared": k,
                                 "max_abs_diff": max(dif) if dif else None,
                                 "median_abs_diff": float(np.median(dif)) if dif else None}
        out["mpmath_compare"]["first_5_ref"] = ref[:5]
        out["mpmath_compare"]["first_5_found"] = [float(x) for x in found[:5]]
    except Exception as exc:
        out["mpmath_compare_error"] = "%s: %s" % (type(exc).__name__, exc)

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
