"""GPU Riemann–Siegel Z(t) for the critical line, from first principles.

Büthe's method needs Z(t) = e^{iθ(t)}·ζ(1/2+it) at very many points.  This module
implements it in a way that is entirely specified by standard formulas (no tables of
exotic constants), so it can be checked against an independent high-precision
implementation:

  * ζ(1/2+it) by the Euler–Maclaurin formula (vectorised over n and t);
  * the Riemann–von Mangoldt angle θ(t) = arg Γ(1/4+it/2) − (t/2)·log π, with the
    complex log-gamma evaluated by the Stirling series (valid for |z| ≥ 20).

Validation (this script): against mpmath at the 200 *verified* zeros of ζ (residual
|ζ(1/2+iγ)| ≤ 6.66e-22, oracle-exact), and against mpmath's ζ on random points.

Usage:  python3 gpu_zeta_z.py --shard part-1-200.npz [--out gpu_zeta_z.json]
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
import torch

DT = torch.float64
CT = torch.complex128

# Bernoulli numbers B_2, B_4, ..., B_14 (exact rationals as floats; the EM tail is tiny).
BERNOULLI = [1.0 / 6.0, -1.0 / 30.0, 1.0 / 42.0, -1.0 / 30.0, 5.0 / 66.0, -691.0 / 2730.0, 7.0 / 6.0]


def factorial(n):
    f = 1.0
    for i in range(2, n + 1):
        f *= i
    return f


def zeta_em(t: torch.Tensor, N: int, K: int = 6) -> torch.Tensor:
    """ζ(1/2+it) by Euler–Maclaurin, vectorised over t."""
    s = torch.complex(0.5 * torch.ones_like(t), t)
    n = torch.arange(1, N, dtype=DT)   # sum to N-1; the tail [N, inf) is the integral term
    # sum_{n<=N} n^{-s} = exp(-s * log n), summed over n (the outer dim) for each t
    logn = torch.log(n)
    partial = torch.exp(-s.unsqueeze(1) * logn.unsqueeze(0)).sum(dim=1)
    N_ = torch.tensor(float(N), dtype=DT)
    out = partial + N_ ** (1 - s) / (s - 1) + 0.5 * N_ ** (-s)
    # correction terms: B_{2k}/(2k)! * (s)_{2k-1} * N^{-s-2k+1}
    for k in range(1, K + 1):
        b = BERNOULLI[k - 1] / factorial(2 * k)
        # rising factorial (s)_{2k-1}
        rf = torch.ones_like(s)
        for j in range(2 * k - 1):
            rf = rf * (s + j)
        out = out + b * rf * N_ ** (-s - 2 * k + 1)
    return out


def theta_rmv(t: torch.Tensor) -> torch.Tensor:
    """Riemann–von Mangoldt angle θ(t) = arg Γ(1/4+it/2) − (t/2)·log π (Stirling series)."""
    z = torch.complex(0.25 * torch.ones_like(t), 0.5 * t)
    # log Γ(z) ≈ (z-1/2)log z - z + 0.5 log(2π) + Σ B_{2k}/(2k(2k-1) z^{2k-1})
    logz = torch.log(z)
    lg = (z - 0.5) * logz - z + 0.5 * math.log(2 * math.pi)
    inv = 1.0 / z
    for k in range(1, 9):
        b = BERNOULLI[k - 1] if k - 1 < len(BERNOULLI) else 0.0
        lg = lg + b / (2 * k * (2 * k - 1)) * inv ** (2 * k - 1)
    return lg.imag - 0.5 * t * math.log(math.pi)


def Z_value(t: torch.Tensor, N: int, K: int = 6) -> torch.Tensor:
    """Z(t) = e^{iθ(t)}·ζ(1/2+it)."""
    z = zeta_em(t, N, K)
    th = theta_rmv(t)
    return torch.exp(torch.complex(torch.zeros_like(th), th)) * z


def mp_Z(t: float, dps: int = 40):
    """Reference Z(t) from mpmath (independent of the implementation above)."""
    import mpmath as mp
    mp.mp.dps = dps
    s = mp.mpc(mp.mpf('0.5'), t)
    z = mp.zeta(s)
    # θ(t) = arg Γ(1/4 + it/2) − (t/2) log π
    g = mp.gamma(mp.mpc(mp.mpf('0.25'), t / 2))
    th = mp.arg(g) - (t / 2) * mp.log(mp.pi)
    return mp.exp(mp.j * th) * z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--shard', default='part-1-200.npz')
    ap.add_argument('--out', default='gpu_zeta_z.json')
    ap.add_argument('--N', type=int, default=400)
    ap.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    args = ap.parse_args()
    dev = torch.device(args.device)
    out = {'device': str(dev), 'torch': torch.__version__, 'N': args.N}

    # --- 1. accuracy at the verified zeros ---
    if os.path.exists(args.shard):
        data = np.load(args.shard)
        gam = data['gamma']
        resid = data['resid']
        t = torch.as_tensor(gam, dtype=DT, device=dev)
        Z = Z_value(t, args.N)
        mag = Z.abs().cpu().numpy()
        out['zeros_check'] = {
            'zeros': int(len(gam)),
            'shard_max_resid': float(np.max(resid)),
            'max_abs_Z_at_zeros': float(np.max(mag)),
            'median_abs_Z_at_zeros': float(np.median(mag)),
            'verdict': 'PASS' if float(np.max(mag)) < 1e-9 else 'FAIL',
        }

    # --- 2. cross-check against mpmath on random points ---
    import mpmath as mp
    mp.mp.dps = 40
    rng = np.random.default_rng(20261206)
    pts = rng.uniform(20.0, 5000.0, size=40)
    tp = torch.as_tensor(pts, dtype=DT, device=dev)
    Zg = Z_value(tp, args.N).cpu().numpy()
    errs = []
    for p, g in zip(pts, Zg):
        ref = mp_Z(float(p))
        errs.append(abs(complex(g) - complex(ref)))
    out['mpmath_cross_check'] = {
        'points': len(pts), 'range': [20.0, 5000.0], 'dps': 40,
        'max_abs_error': float(np.max(errs)), 'median_abs_error': float(np.median(errs)),
    }

    # --- 3. throughput ---
    for n in (10000, 100000, 1000000):
        tt = torch.linspace(100.0, 100000.0, n, dtype=DT, device=dev)
        if dev.type == 'cuda':
            torch.cuda.synchronize()
        t0 = time.time()
        _ = Z_value(tt, args.N)
        if dev.type == 'cuda':
            torch.cuda.synchronize()
        dt = time.time() - t0
        out.setdefault('throughput', []).append({
            'points': n, 'N': args.N, 'seconds': dt, 'points_per_second': n / dt})
    with open(args.out, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()