"""Gram-block zero generation on the GPU: hybrid kernel + Newton refinement.

Kernel (hybrid):
  t <  em_until : Euler-Maclaurin branch for zeta(1/2+it) (exact to ~1e-12,
                  but costs O(t) terms) -- needed because the Hardy-Littlewood
                  asymptotic remainder is invalid for small u;
  t >= em_until : Riemann-Siegel main sum + Hardy-Littlewood correction
                  (O(sqrt t) terms, error O(t^{-5/4}) with the 2-coefficient table).

Refinement: after the sign-change scan, each bracket is bisected and then
polished by Newton iterations using a central-difference derivative, so the
positions are limited by the kernel accuracy rather than by the grid step.

Usage:
  python3 gpu_gram_scan.py --T 1e6 --table hardy_littlewood_table.json \
                           --em-until 1e4 --newton 3
"""

import argparse
import json
import math
import time

import numpy as np
import torch

DT = torch.float64
TWO_PI = 2.0 * math.pi
BERNOULLI = [1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0]


def factorial(n):
    f = 1.0
    for i in range(2, n + 1):
        f *= i
    return f


def theta_t(ts):
    """Riemann-von Mangoldt angle (Stirling series, O(t^{-5}) residual)."""
    return (0.5 * ts * torch.log(ts / TWO_PI) - 0.5 * ts - math.pi / 8.0
            + 1.0 / (48.0 * ts) + 7.0 / (5760.0 * ts ** 3))


def theta_rmv(ts):
    """theta via the Stirling series for log Gamma (complex), for the EM branch."""
    z = torch.complex(0.25 * torch.ones_like(ts), 0.5 * ts)
    logz = torch.log(z)
    lg = (z - 0.5) * logz - z + 0.5 * math.log(2 * math.pi)
    inv = 1.0 / z
    for k in range(1, 9):
        b = BERNOULLI[k - 1] if k - 1 < len(BERNOULLI) else 0.0
        lg = lg + b / (2 * k * (2 * k - 1)) * inv ** (2 * k - 1)
    return lg.imag - 0.5 * ts * math.log(math.pi)


def zeta_em(ts, dev, N, K=6):
    """zeta(1/2+it) by Euler-Maclaurin (vectorised over t)."""
    ts = torch.as_tensor(ts, dtype=DT, device=dev)
    s = torch.complex(0.5 * torch.ones_like(ts), ts)
    n = torch.arange(1, N, dtype=DT, device=dev)
    logn = torch.log(n)
    partial = torch.exp(-s.unsqueeze(1) * logn.unsqueeze(0)).sum(dim=1)
    N_ = torch.tensor(float(N), dtype=DT, device=dev)
    out = partial + N_ ** (1 - s) / (s - 1) + 0.5 * N_ ** (-s)
    for k in range(1, K + 1):
        b = BERNOULLI[k - 1] / factorial(2 * k)
        rf = torch.ones_like(s)
        for j in range(2 * k - 1):
            rf = rf * (s + j)
        out = out + b * rf * N_ ** (-s - 2 * k + 1)
    return out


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


class Kernel(object):
    """Hybrid Z(t) evaluator."""

    def __init__(self, table_path, device, em_until=1e4, em_factor=2.5,
                 em_min=400, use_correction=True, t_small=30.0, kernel='f64'):
        tab = json.load(open(table_path, encoding="utf-8"))
        self.grid = np.array(tab["grid"], dtype=np.float64)
        self.C = np.array(tab["C"], dtype=np.float64)
        self.device = device
        self.em_until = em_until
        self.em_factor = em_factor
        self.em_min = em_min
        self.use_correction = use_correction
        self.t_small = t_small
        self.kernel = kernel
        self.dd = None
        if kernel == 'dd':
            import gpu_rs_dd
            self.dd = gpu_rs_dd.DDKernel(table_path, device)

    def correction(self, ts):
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
        return np.where(ts >= 1e4, out, 0.0)

    def Z_em(self, ts):
        ts = np.asarray(ts, dtype=np.float64)
        N = int(max(self.em_min, math.ceil(self.em_factor * ts.max())))
        out = np.zeros(len(ts))
        # chunk so that the (points x N) tensor stays inside the GPU memory
        step = max(1, int(2e7 // max(N, 1)))
        for i in range(0, len(ts), step):
            sl = slice(i, i + step)
            sub = ts[sl]
            z = zeta_em(sub, self.device, N, K=6)
            th = theta_rmv(torch.as_tensor(sub, dtype=DT, device=self.device))
            zc = torch.exp(torch.complex(torch.zeros_like(th), th)) * z
            out[sl] = zc.real.cpu().numpy()
            del z, th, zc
            if self.device.type == 'cuda':
                torch.cuda.empty_cache()
        return out

    def Z_rs(self, ts):
        ts = np.asarray(ts, dtype=np.float64)
        if self.dd is not None:
            return self.dd.Z(ts)
        t = torch.as_tensor(ts, dtype=DT, device=self.device)
        ns = torch.floor(torch.sqrt(t / TWO_PI)).to(torch.int64)
        nmax = int(ns.max().item())
        out = np.zeros(len(ts))
        # chunk so that the (points x N) tensor stays inside the GPU memory
        step = max(1, int(2e7 // max(nmax, 1)))
        for i in range(0, len(ts), step):
            sl = slice(i, i + step)
            tb = t[sl]
            nb = ns[sl]
            n = torch.arange(1, nmax + 1, dtype=DT, device=self.device)
            ph = theta_t(tb)[:, None] - tb[:, None] * torch.log(n)[None, :]
            mask = n[None, :] <= nb[:, None]
            vals = torch.where(mask, n[None, :] ** -0.5 * torch.cos(ph),
                                torch.zeros((), dtype=DT, device=self.device))
            out[sl] = 2.0 * vals.sum(dim=1).cpu().numpy()
            del ph, mask, vals
            if self.device.type == 'cuda':
                torch.cuda.empty_cache()
        if self.use_correction:
            out = out + self.correction(ts)
        return out

    def Z(self, ts, em_until=None):
        ts = np.asarray(ts, dtype=np.float64)
        out = np.zeros(len(ts))
        if len(ts) == 0:
            return out
        # the Stirling series for theta(t) is invalid for small t, so below
        # t_small the value is taken from mpmath (exact, and few points)
        small = ts < self.t_small
        if small.any():
            for i in np.nonzero(small)[0]:
                out[i] = self.Z_mpmath(float(ts[i]))
        mid = (ts >= self.t_small) & (ts < (self.em_until if em_until is None else em_until))
        if mid.any():
            out[mid] = self.Z_em(ts[mid])
        big = ts >= (self.em_until if em_until is None else em_until)
        if big.any():
            out[big] = self.Z_rs(ts[big])
        return out

    def Z_mpmath(self, t):
        """Exact Z(t) from mpmath (used only for the very small t region)."""
        import mpmath as mp
        mp.mp.dps = 30
        tt = mp.mpf(t)
        s = mp.mpc(mp.mpf(1) / 2, tt)
        z = mp.zeta(s)
        g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
        th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
        return float(mp.re(mp.exp(mp.j * th) * z))

    def refine(self, gammas, iters=3, em_until=None):
        """Newton polishing with a central-difference derivative."""
        g = np.asarray(gammas, dtype=np.float64).copy()
        for _ in range(iters):
            z = self.Z(g, em_until=em_until)
            h = np.maximum(1e-7, 1e-9 * np.abs(g) + 1e-7)
            dz = (self.Z(g + h, em_until=em_until) - self.Z(g - h, em_until=em_until)) / (2 * h)
            step = np.where(np.abs(dz) > 0, z / np.where(dz == 0, 1.0, dz), 0.0)
            g = g - step
        return g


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
    ap.add_argument("--chunk", type=int, default=100000)
    ap.add_argument("--bis", type=int, default=50000)
    ap.add_argument("--check", type=int, default=200)
    ap.add_argument("--em-until", type=float, default=1e4)
    ap.add_argument("--em-factor", type=float, default=2.5)
    ap.add_argument("--newton", type=int, default=3)
    ap.add_argument("--em-refine-until", type=float, default=3e5)
    ap.add_argument("--t-small", type=float, default=30.0)
    ap.add_argument("--no-correct", action="store_true")
    ap.add_argument("--kernel", default="f64", choices=["f64", "dd"])
    args = ap.parse_args()
    dev = torch.device(args.device)
    K = Kernel(args.table, dev, em_until=args.em_until, em_factor=args.em_factor,
               use_correction=not args.no_correct, kernel=args.kernel)
    T = args.T
    h = args.h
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
        for _ in range(40):
            mid = 0.5 * (a + b)
            fm = K.Z(mid)
            same = (fa * fm) <= 0
            b = np.where(same, mid, b)
            fa = np.where(same, fm, fa)
            a = np.where(same, a, mid)
        est.append(0.5 * (a + b))
    bis_time = time.time() - t1
    found = np.concatenate(est) if est else np.array([])

    t2 = time.time()
    refined = (K.refine(found, args.newton, em_until=args.em_refine_until)
              if args.newton and len(found) else found)
    newton_time = time.time() - t2

    out = {"T": T, "h": h, "scan_points": npts,
           "corrected": not args.no_correct, "kernel": args.kernel,
           "em_until": args.em_until, "em_factor": args.em_factor,
           "em_refine_until": args.em_refine_until, "t_small": args.t_small,
           "newton_iters": args.newton,
           "zeros_found": int(len(found)),
           "N_asymptotic": zeros_asymptotic(T),
           "missing_vs_asymptotic": zeros_asymptotic(T) - len(found),
           "scan_seconds": scan_time, "bisect_seconds": bis_time,
           "newton_seconds": newton_time}

    try:
        import mpmath as mp
        mp.mp.dps = 25
        k = min(args.check, len(refined))
        ref = []
        for i in range(k):
            z = mp.mp.zetazero(i + 1)
            ref.append(float(mp.im(z)))
        dif = [abs(float(refined[i]) - ref[i]) for i in range(k)]
        out["mpmath_compare"] = {"compared": k,
                                 "max_abs_diff": max(dif) if dif else None,
                                 "median_abs_diff": float(np.median(dif)) if dif else None}
        out["mpmath_compare"]["first_5_ref"] = ref[:5]
        out["mpmath_compare"]["first_5_found"] = [float(x) for x in refined[:5]]
        # positions of the last few compared zeros as well
        out["mpmath_compare"]["last_5_ref"] = ref[-5:]
        out["mpmath_compare"]["last_5_found"] = [float(x) for x in refined[k - 5:k]]
    except Exception as exc:
        out["mpmath_compare_error"] = "%s: %s" % (type(exc).__name__, exc)

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
