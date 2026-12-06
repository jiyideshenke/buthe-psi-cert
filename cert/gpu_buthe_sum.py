"""Büthe's explicit-formula sum over the critical-line zeros, evaluated on the GPU.

Reference
----------
J. Büthe, *An analytic method for bounding ψ(x)*, Math. Comp. 87 (2018), 1991–2009,
DOI 10.1090/mcom/3264, arXiv:1511.02032v1.

The smoothed explicit formula behind Büthe's method is

    x − ψ_{c,ε}(x) = (1 / ℓ_{c,ε}(i/2)) · Σ_ρ  ℓ_{c,ε}(ρ/i − 1/(2i)) / ρ · x^ρ  + O(2)

with Logan's function

    ℓ_{c,ε}(t) = (c / sinh c) · sinh(√(c² − (ε t)²)) / √(c² − (ε t)²).

For a critical-line zero ρ = 1/2 + iγ one has ρ/i − 1/(2i) = γ (real), so the sum becomes

    Σ = √x · Σ_γ  ℓ_{c,ε}(γ) · e^{iγ log x} / (1/2 + iγ),

a batched complex reduction over the zeros.  That reduction is the stage whose cost is
proportional to the *number* of zeros, and Büthe needs the zeros up to T = 10^11
(≈3.8·10^10 of them), which is exactly what a GPU is for.  (The other half — producing
and certifying the zeros themselves — needs Odlyzko–Schönage style multiple evaluation
and is *not* implemented here; see docs/.)

What this script does
---------------------
1. **Implementation check**: evaluate the sum on the GPU (torch, complex128) and on the CPU
   (mpmath, 40 dps) for the first 200 *verified* zeros (part-1-200.npz, |ζ(1/2+iγ)| ≤ 6.7e-22)
   and report the discrepancy.  200 zeros do NOT make the explicit formula converge — this
   compares two implementations of the same truncated sum, nothing more.
2. **Throughput**: measure zeros/second on the GPU for synthetic zero batches and extrapolate
   the cost of the full T = 10^11 zero set for this summation stage.

Usage:  python3 gpu_buthe_sum.py --shard part-1-200.npz [--out gpu_buthe_sum.json]
"""
import argparse
import json
import math
import os
import sys
import time


def mp_logan(c, eps, t):
    import mpmath as mp
    z = mp.mpc(c) ** 2 - (eps * t) ** 2
    s = mp.sqrt(z)
    return (c / mp.sinh(c)) * mp.sinh(s) / s


def mp_sum(gammas, x, c, eps):
    """Reference evaluation of Σ = √x Σ_γ ℓ_{c,ε}(γ) e^{iγ log x} / (1/2 + iγ) (mpmath)."""
    import mpmath as mp
    mp.mp.dps = 40
    lx = mp.log(mp.mpf(x))
    sq = mp.sqrt(mp.mpf(x))
    total = mp.mpc(0)
    for g in gammas:
        gg = mp.mpf(g)
        lg = mp_logan(c, eps, gg)
        # x^rho = x^(1/2) * e^(i*gamma*log x)  (rho = 1/2 + i*gamma)
        total += lg * sq * mp.e ** (mp.mpc(0, gg) * lx) / mp.mpc(0.5, gg)
    return total


def torch_logan(c, eps, g):
    import torch
    z = torch.complex(c * c - (eps * g) ** 2, torch.zeros_like(g))
    s = torch.sqrt(z)
    return (c / torch.sinh(torch.tensor(c, dtype=torch.float64))) * torch.sinh(s) / s


def torch_sum(gammas, x, c, eps, device):
    import torch
    g = torch.as_tensor(gammas, dtype=torch.float64, device=device)
    lg = torch_logan(c, eps, g)
    lx = math.log(x)
    sq = math.sqrt(x)
    xrho = torch.exp(torch.complex(torch.zeros_like(g), g * lx)) * sq
    rho = torch.complex(torch.full_like(g, 0.5), g)
    return (lg * xrho / rho).sum().item()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--shard', default='part-1-200.npz')
    ap.add_argument('--out', default='gpu_buthe_sum.json')
    ap.add_argument('--c', type=float, default=26.0)
    ap.add_argument('--eps', type=float, default=1.7e-8)
    ap.add_argument('--x', type=float, default=3.6219716654216e13)
    ap.add_argument('--batch', type=int, nargs='*', default=[100000, 1000000, 4000000])
    args = ap.parse_args()

    import numpy as np
    import torch

    dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    res = {'device': str(dev), 'torch': torch.__version__,
           'cuda_available': bool(torch.cuda.is_available()),
           'parameters': {'c': args.c, 'eps': args.eps, 'x': args.x}}

    # ---- 1. implementation check on the verified shard ----
    if os.path.exists(args.shard):
        data = np.load(args.shard)
        gammas = data['gamma']
        resid = data['resid']
        check = {'shard': args.shard, 'zeros': int(len(gammas)),
                 'max_resid': float(np.max(resid)), 'median_resid': float(np.median(resid))}
        t0 = time.time()
        gpu_val = torch_sum(gammas, args.x, args.c, args.eps, dev)
        t_gpu = time.time() - t0
        t0 = time.time()
        mp_val = mp_sum(gammas, args.x, args.c, args.eps)
        t_mp = time.time() - t0
        import mpmath as mp
        mpv = mp.mpc(gpu_val)
        diff = abs(mpv - mp_val)
        check.update({'gpu_sum_re': float(mpv.real), 'gpu_sum_im': float(mpv.imag),
                      'mpmath_sum_re': float(mp_val.real), 'mpmath_sum_im': float(mp_val.imag),
                      'abs_diff': float(diff),
                      'rel_diff': float(diff / abs(mp_val)) if mp_val != 0 else None,
                      'gpu_seconds': t_gpu, 'mpmath_seconds': t_mp})
        res['implementation_check'] = check
    else:
        res['implementation_check'] = {'skipped': 'shard not found: ' + args.shard}

    # ---- 2. throughput ----
    thr = []
    for n in args.batch:
        g = np.linspace(14.0, 1.0e6, n, dtype=np.float64)
        torch.cuda.synchronize() if dev.type == 'cuda' else None
        t0 = time.time()
        _ = torch_sum(g, args.x, args.c, args.eps, dev)
        torch.cuda.synchronize() if dev.type == 'cuda' else None
        dt = time.time() - t0
        thr.append({'zeros': n, 'seconds': dt, 'zeros_per_second': n / dt})
    res['throughput'] = thr

    # ---- 3. extrapolation to the full zero set ----
    T = 1.0e11
    n_zeros = T / (2 * math.pi) * math.log(T / (2 * math.pi)) - T / (2 * math.pi) + 7.0 / 8.0
    res['full_scale'] = {'T': T, 'zeros_up_to_T': n_zeros}
    if thr:
        best = max(thr, key=lambda r: r['zeros_per_second'])
        res['full_scale']['zeros_per_second'] = best['zeros_per_second']
        res['full_scale']['seconds_for_all_zeros'] = n_zeros / best['zeros_per_second']
        res['full_scale']['hours_for_all_zeros'] = n_zeros / best['zeros_per_second'] / 3600.0
    with open(args.out, 'w', encoding='utf-8') as fh:
        json.dump(res, fh, indent=1, ensure_ascii=False)
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    sys.exit(main())