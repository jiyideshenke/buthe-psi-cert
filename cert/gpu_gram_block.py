"""Production Gram-block zero generation.

Method
------
The uniform grid used by gpu_gram_scan.py needs O(T/h) samples, hopeless for
T = 1e11.  The classical Gram method evaluates Z only at the Gram points g_n
(theta(g_n) = n*pi):

  * Gram law: the number of zeros of Z in the block [g_n, g_{n+1}] is odd iff
    sign(Z(g_n)) != sign(Z(g_{n+1})).
  * The Gram block length 2*pi/theta'(g) equals the local zero spacing
    2*pi/log(t/2pi), so a block typically contains exactly one zero.

So the cost is one Z evaluation per Gram point, i.e. one per zero.

Each odd block is refined by a short sub-scan (sign changes inside the block)
followed by Newton iterations using the analytic derivative

    d/dt cos(phi(t,n)) = -sin(phi) * (theta'(t) - log n),

which needs no extra Z evaluations.

Usage:
  python3 gpu_gram_block.py --T 1e8 --table hl_table_ld2.json --kernel dd \
                           --out gpu_gram_block.json
"""

import argparse
import json
import math
import os
import time

import numpy as np
import torch

import gpu_rs_dd as D

TWO_PI = 2.0 * math.pi


def theta_np(t):
    t = np.asarray(t, dtype=np.float64)
    return (0.5 * t * np.log(t / TWO_PI) - 0.5 * t - math.pi / 8.0
            + 1.0 / (48.0 * t) + 7.0 / (5760.0 * t ** 3))


def dtheta_np(t):
    t = np.asarray(t, dtype=np.float64)
    return 0.5 * np.log(t / TWO_PI) + 1.0 / (24.0 * t)


def gram_points(T):
    """Gram points g_n with theta(g_n) = n*pi, up to T."""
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
    return np.array(gs), n


def zeros_asymptotic(T):
    u = T / TWO_PI
    return u * math.log(u) - u + 7.0 / 8.0


def zeros_count_interval(T):
    """N(T) with the Riemann-von Mangoldt error bound.

    N(T) = (T/2pi) log(T/2pi) - T/2pi + 7/8 + S(T) + O(1/T),
    |S(T)| <= (log T + 2) / (8 pi).
    """
    n0 = zeros_asymptotic(T)
    b = (math.log(T) + 2.0) / (8.0 * math.pi)
    return n0 - b, n0 + b


class GramScanner(object):

    def __init__(self, kernel, device, chunk=20000):
        self.K = kernel
        self.device = device
        self.chunk = chunk

    def Z(self, ts):
        return self.K.Z(ts)

    def Z_dZ(self, ts):
        """Z(t) and dZ/dt at the same points (one pass)."""
        ts = np.asarray(ts, dtype=np.float64)
        t = torch.as_tensor(ts, dtype=D.DT, device=self.device)
        ns = torch.floor(torch.sqrt(t / TWO_PI)).to(torch.int64)
        nmax = int(ns.max().item())
        n = torch.arange(1, nmax + 1, dtype=D.DT, device=self.device)
        lt_h, lt_l = D.n_dd_log(ts.copy(), np.zeros_like(ts))
        lt_h = torch.as_tensor(lt_h, dtype=D.DT, device=self.device)[:, None]
        lt_l = torch.as_tensor(lt_l, dtype=D.DT, device=self.device)[:, None]
        lp_h = torch.as_tensor(self.K.lp_h, dtype=D.DT, device=self.device)
        lp_l = torch.as_tensor(self.K.lp_l, dtype=D.DT, device=self.device)
        L_h, L_l = D.t_dd_add(lt_h, lt_l, -lp_h, -lp_l)
        two_ln_h, two_ln_l = D.t_dd_mul(self.K.ln_h[None, :nmax], self.K.ln_l[None, :nmax], 2.0, 0.0)
        L_h, L_l = D.t_dd_add(L_h, L_l, -two_ln_h, -two_ln_l)
        half = (0.5 * t)[:, None]
        p_h, p_l = D.t_dd_mul(L_h, L_l, half, torch.zeros_like(half))
        p_h, p_l = D.t_dd_add(p_h, p_l, -half, torch.zeros_like(half))
        p_h, p_l = D.t_dd_add(p_h, p_l, -D.PI_HI / 8.0, -D.PI_LO / 8.0)
        inv = (1.0 / (48.0 * t))[:, None]
        p_h, p_l = D.t_dd_add(p_h, p_l, inv, torch.zeros_like(inv))
        inv3 = (7.0 / (5760.0 * t ** 3))[:, None]
        p_h, p_l = D.t_dd_add(p_h, p_l, inv3, torch.zeros_like(inv3))
        c_hi = torch.cos(p_h)
        s_hi = torch.sin(p_h)
        cos_lo = 1.0 - 0.5 * p_l * p_l
        sin_lo = p_l
        w = (n ** -0.5)[None, :]
        terms = w * (c_hi * cos_lo - s_hi * sin_lo)
        mask = n[None, :] <= ns[:, None]
        terms = torch.where(mask, terms, torch.zeros((), dtype=D.DT, device=self.device))
        z = 2.0 * terms.sum(dim=1).cpu().numpy()
        dth = (0.5 * torch.log(t / TWO_PI) + 1.0 / (24.0 * t))[:, None]
        dterms = -2.0 * w * (s_hi * cos_lo + c_hi * sin_lo) * (dth - torch.log(n)[None, :])
        dterms = torch.where(mask, dterms, torch.zeros((), dtype=D.DT, device=self.device))
        dz = dterms.sum(dim=1).cpu().numpy()
        return z + self.K.correction(ts), dz


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=1e8)
    ap.add_argument("--out", default="gpu_gram_block.json")
    ap.add_argument("--table", default="hl_table_ld2.json")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--kernel", default="dd", choices=["f64", "dd"])
    ap.add_argument("--chunk", type=int, default=20000)
    ap.add_argument("--sub", type=int, default=4)
    ap.add_argument("--passes", type=int, default=1,
                    help="a second pass uses a shifted sub-grid; the two lists are merged")
    ap.add_argument("--newton", type=int, default=2)
    ap.add_argument("--check", type=int, default=20)
    ap.add_argument("--t-min", type=float, default=1e4,
                    help="the Hardy-Littlewood remainder is only valid above this height")
    args = ap.parse_args()
    dev = torch.device(args.device)
    K = D.DDKernel(args.table, dev)
    S = GramScanner(K, dev, chunk=args.chunk)

    t0 = time.time()
    gs, ng = gram_points(args.T)
    keep = gs >= args.t_min
    gs = gs[keep]
    if len(gs) < 3:
        raise SystemExit("no Gram points above t-min")
    t_gram = time.time() - t0
    t0 = time.time()
    zs = []
    for i in range(0, len(gs), args.chunk):
        zs.append(S.Z(gs[i:i + args.chunk]))
    zs = np.concatenate(zs)
    t_eval = time.time() - t0
    odd = np.nonzero(np.sign(zs[:-1]) != np.sign(zs[1:]))[0]
    odd_blocks = int(len(odd))
    all_blocks = np.arange(len(gs) - 1)

    t0 = time.time()
    a = gs[all_blocks]
    b = gs[all_blocks + 1]
    found = []
    all_runs = []
    for i in range(0, len(a), args.chunk):
        aa = a[i:i + args.chunk]
        bb = b[i:i + args.chunk]
        if args.passes > 1 and (i // args.chunk) % args.passes == 1:
            fr = np.concatenate(([0.0], (np.arange(0, args.sub + 1) + 0.5) / float(args.sub + 1), [1.0]))[None, :]
        else:
            fr = np.concatenate(([0.0], np.arange(1, args.sub + 1) / float(args.sub + 1), [1.0]))[None, :]
        xs = aa[:, None] + fr * (bb - aa)[:, None]
        flat = xs.reshape(-1)
        zz = []
        for j in range(0, len(flat), args.chunk):
            zz.append(S.Z(flat[j:j + args.chunk]))
        zz = np.concatenate(zz).reshape(xs.shape)
        sgn = np.sign(zz)
        rows, cols = np.nonzero(sgn[:, :-1] * sgn[:, 1:] < 0)
        if len(rows) == 0:
            continue
        lo = xs[rows, cols].copy()
        hi = xs[rows, cols + 1].copy()
        x = 0.5 * (lo + hi)
        for _ in range(args.newton):
            zz2 = []
            dd2 = []
            for j in range(0, len(x), args.chunk):
                z_, d_ = S.Z_dZ(x[j:j + args.chunk])
                zz2.append(z_)
                dd2.append(d_)
            zz2 = np.concatenate(zz2)
            dd2 = np.concatenate(dd2)
            step = np.where(dd2 != 0, zz2 / np.where(dd2 == 0, 1.0, dd2), 0.0)
            # damp: never move more than the local zero spacing (~2*pi/log(t/2pi))
            spacing = TWO_PI / np.log(x / TWO_PI)
            step = np.clip(step, -2.0 * spacing, 2.0 * spacing)
            x = x - step
        found.append(x)
    found = np.concatenate(found) if found else np.array([])
    if len(found) > 1:
        found = np.sort(found)
        keep = np.ones(len(found), dtype=bool)
        prev = found[0]
        for j in range(1, len(found)):
            if found[j] - prev > 1e-6:
                prev = found[j]
            else:
                keep[j] = False
        found = found[keep]
    t_ref = time.time() - t0

    out = {"T": args.T, "kernel": args.kernel, "gram_points": int(len(gs)),
           "odd_blocks": odd_blocks,
           "blocks_scanned": int(len(all_blocks)), "zeros_found": int(len(found)),
           "t_min": args.t_min,
           "N_asymptotic_above_t_min": zeros_asymptotic(args.T) - zeros_asymptotic(args.t_min),
           "N_count_interval": [zeros_count_interval(args.T)[0] - zeros_count_interval(args.t_min)[1],
                                zeros_count_interval(args.T)[1] - zeros_count_interval(args.t_min)[0]],
           "missing_vs_asymptotic": (zeros_asymptotic(args.T) - zeros_asymptotic(args.t_min)) - len(found),
           "N_asymptotic_total": zeros_asymptotic(args.T),
           "seconds_gram_points": t_gram, "seconds_eval": t_eval,
           "seconds_refine": t_ref,
           "first_10": [float(x) for x in found[:10]]}
    try:
        import mpmath as mp
        mp.mp.dps = 25
        # binary search for the first zero at or above t_min (zetazero is monotone)
        lo_n, hi_n = 1, 1000000
        while lo_n < hi_n:
            mid_n = (lo_n + hi_n) // 2
            if float(mp.im(mp.mp.zetazero(mid_n))) < args.t_min:
                lo_n = mid_n + 1
            else:
                hi_n = mid_n
        n0 = lo_n - 1
        k = min(args.check, max(0, len(found)))
        ref = [float(mp.im(mp.mp.zetazero(n0 + i + 1))) for i in range(k)]
        dif = [abs(float(found[i]) - ref[i]) for i in range(k)]
        out["mpmath_compare"] = {"compared": k, "max_abs_diff": max(dif) if dif else None,
                                 "median_abs_diff": float(np.median(dif)) if dif else None}
    except Exception as exc:
        out["mpmath_compare_error"] = "%s: %s" % (type(exc).__name__, exc)
    np.save(args.out.replace(".json", "_zeros.npy"), found)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
