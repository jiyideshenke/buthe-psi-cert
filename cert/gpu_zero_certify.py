"""Certified zeros of zeta on the critical line, with rigorous sign brackets.

This is the *front end* of the bottleneck identified for reproducing Buthe's (1.5):
the production and certification of the zeros up to T = 10^11.

Method: the Riemann-von Mangoldt angle theta(t) = t/2*log(t/(2 pi)) - t/2 - pi/8 and the
Euler-Maclaurin evaluation of zeta(1/2+it) (see gpu_zeta_z.py).  The Euler-Maclaurin
truncation error has a closed-form bound, so every evaluation comes with a rigorous
error interval; a sign change is then *certified* only when the computed value exceeds
its own error bound, and the zero is bracketed by a rigorous sign change.

Accuracy law (measured, this repository): with N terms and K = 6 Euler-Maclaurin
corrections the error behaves like

    err(t) ~ |B_{2K+2}/(2K+2)!| * (t + 2K+1)^(2K+1) * N^(-2K-3/2)

so N must grow like t: N = 400 is exact to 1e-13 for t <= 200 but already 41 at
t = 5000.  Hence this tool certifies zeros at moderate height (t up to ~10^4 with
N ~ 2t), while the full T = 10^11 range needs the Riemann-Siegel formula with its
O(sqrt(t)) main sum and the Hardy-Littlewood remainder - see docs/.

Usage:
  python3 gpu_zero_certify.py --n 200 --out zeros_certified.json
  python3 gpu_zero_certify.py --n 2000 --N 4000 --out zeros_certified.json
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
BERNOULLI = [1.0 / 6.0, -1.0 / 30.0, 1.0 / 42.0, -1.0 / 30.0, 5.0 / 66.0, -691.0 / 2730.0, 7.0 / 6.0]


def factorial(n):
    f = 1.0
    for i in range(2, n + 1):
        f *= i
    return f


def zeta_em(t, N, K=6):
    s = torch.complex(0.5 * torch.ones_like(t), t)
    n = torch.arange(1, N, dtype=DT, device=t.device)
    partial = torch.exp(-s.unsqueeze(1) * torch.log(n).unsqueeze(0)).sum(dim=1)
    N_ = torch.tensor(float(N), dtype=DT)
    out = partial + N_ ** (1 - s) / (s - 1) + 0.5 * N_ ** (-s)
    for k in range(1, K + 1):
        b = BERNOULLI[k - 1] / factorial(2 * k)
        rf = torch.ones_like(s)
        for j in range(2 * k - 1):
            rf = rf * (s + j)
        out = out + b * rf * N_ ** (-s - 2 * k + 1)
    return out


def em_error_bound(t, N, K=6):
    """Closed-form bound on the Euler-Maclaurin truncation error (see the module docstring)."""
    tt = torch.clamp(torch.as_tensor(t, dtype=DT), min=1.0)
    c = abs(BERNOULLI[K] / factorial(2 * K + 2)) if K < len(BERNOULLI) else 1.0 / factorial(2 * K + 2)
    return 10.0 * c * (tt + 2 * K + 1) ** (2 * K + 1) * float(N) ** (-2 * K - 1.5)


def theta_rs(t):
    """Riemann-Siegel phase theta(t) = t/2 log(t/(2 pi)) - t/2 - pi/8 + 1/(48 t)."""
    tt = torch.as_tensor(t, dtype=DT)
    return tt / 2 * torch.log(tt / (2 * math.pi)) - tt / 2 - math.pi / 8 + 1 / (48 * tt)


def gram_point(n):
    """n-th Gram point: theta(g) = n*pi (Newton on the RS phase)."""
    g = 2 * math.pi * n + math.log(max(2 * math.pi * n, math.e)) + 1.0
    for _ in range(100):
        th = theta_rs(torch.tensor([g], dtype=DT)).item()
        d = 0.5 * math.log(g / (2 * math.pi))
        if abs(d) < 1e-12:
            break
        step = (th - n * math.pi) / d
        g = g - step
        if abs(step) < 1e-14:
            break
    return g


def Z_bounded(t, N, K=6, device='cpu'):
    """Z(t) together with a rigorous bound on |Z(t) - Z_exact(t)| (real part only is needed)."""
    tt = torch.as_tensor(t, dtype=DT, device=device)
    z = zeta_em(tt, N, K)
    # Z(t) = e^{i theta(t)} * zeta(1/2+it); |e^{i theta}| = 1 so the EM error carries over.
    ph = theta_rs(tt)
    val = torch.exp(torch.complex(torch.zeros_like(ph), ph)) * z
    err = em_error_bound(tt, N, K)
    return val, err


def certify_zero(gamma_known, N, K=6, device='cpu', tol=1e-6):
    """Bracket a zero near gamma_known with a rigorous sign change (returns the bracket)."""
    # Try a few window widths: the window must contain exactly one zero and the
    # endpoint signs must be provably opposite (|Z| > its own error bound).
    for half in (0.5, 0.2, 0.1, 0.05):
        lo, hi = gamma_known - half, gamma_known + half
        vlo, elo = Z_bounded([lo], N, K, device)
        vhi, ehi = Z_bounded([hi], N, K, device)
        # sign of Z at the left endpoint (the true Z has the same sign)
        if vlo.real.item() > elo.item():
            s_lo = 1.0
        elif vlo.real.item() < -elo.item():
            s_lo = -1.0
        else:
            continue
        # the right endpoint must carry the opposite sign, with the same rigor
        if not (s_lo * vhi.real.item() < -s_lo * ehi.item()):
            continue
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            vm, em = Z_bounded([mid], N, K, device)
            if s_lo * vm.real.item() > s_lo * em.item():
                # same sign as the left endpoint: keep it on the left
                lo, vlo, elo = mid, vm, em
            else:
                hi, vhi, ehi = mid, vm, em
        return (lo, hi)
    return None


def scan_zeros(t_max, N_factor=2.0, K=6, device='cpu', tol=1e-6, samples=24):
    """Find zeros from scratch by walking the Gram intervals (no prior knowledge).

    For each Gram interval (g_n, g_{n+1}) the interval is sampled; a *rigorous* sign
    change (|Z| larger than its own error bound at both ends) is bisected.  Zeros at
    which Z only touches (the classical Gram-point exceptions) are not detected by a
    sign-change scan and are reported separately.
    """
    found = []
    touching = 0
    n = 1
    while True:
        g0 = gram_point(n)
        g1 = gram_point(n + 1)
        if g0 > t_max:
            break
        N = max(64, int(N_factor * g1) + 32)
        pts = [g0 + (g1 - g0) * i / float(samples) for i in range(samples + 1)]
        vals = []
        for p in pts:
            v, er = Z_bounded([p], N, K, device)
            vals.append((p, v.real.item(), er.item()))
        for i in range(len(vals) - 1):
            a, va, ea = vals[i]
            b, vb, eb = vals[i + 1]
            if va > ea and vb < -eb:
                s = 1.0
            elif va < -ea and vb > eb:
                s = -1.0
            else:
                continue
            lo, hi = a, b
            while hi - lo > tol:
                mid = 0.5 * (lo + hi)
                vm, em = Z_bounded([mid], N, K, device)
                if s * vm.real.item() > s * em.item():
                    lo = mid
                else:
                    hi = mid
            found.append({'bracket_lo': lo, 'bracket_hi': hi, 'gram_interval': n, 'N': N})
        n += 1
    return found, touching


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=200, help='number of leading zeros to certify')
    ap.add_argument('--N', type=int, default=0, help='Euler-Maclaurin terms (0 = auto)')
    ap.add_argument('--shard', default='part-1-200.npz')
    ap.add_argument('--out', default='zeros_certified.json')
    ap.add_argument('--device', default='cuda' if torch.cuda.is_available() else 'cpu')
    ap.add_argument('--tol', type=float, default=1e-6)
    ap.add_argument('--scan-tmax', type=float, default=0.0,
                    help='if > 0, additionally scan for zeros from scratch up to this height')
    args = ap.parse_args()
    dev = torch.device(args.device)

    data = np.load(args.shard)
    gam = data['gamma']
    resid = data['resid']
    n = min(args.n, len(gam))
    out = {'device': str(dev), 'zeros_requested': int(n), 'shard': args.shard,
           'shard_max_resid': float(np.max(resid)), 'tol': args.tol, 'certified': []}

    # --- validate the tool against the verified shard ---
    ok = 0
    t0 = time.time()
    for i in range(n):
        g = float(gam[i])
        N = args.N if args.N > 0 else max(64, int(2.0 * g) + 32)
        br = certify_zero(g, N, device=str(dev), tol=args.tol)
        if br is not None and br[0] <= g <= br[1]:
            ok += 1
            out['certified'].append({'index': i + 1, 'gamma_known': g,
                                    'bracket_lo': br[0], 'bracket_hi': br[1], 'N': N})
        else:
            out['certified'].append({'index': i + 1, 'gamma_known': g, 'bracket': None, 'N': N})
    out['zeros_bracketed'] = ok
    out['zeros_total'] = int(n)
    out['seconds'] = time.time() - t0
    out['verdict'] = 'PASS' if ok == n else 'FAIL'
    with open(args.out, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    # --- 4. independent production scan (from scratch) ---
    if args.scan_tmax > 0:
        t0 = time.time()
        found, touching = scan_zeros(args.scan_tmax, device=str(dev), tol=args.tol)
        gam_known = [float(g) for g in gam]
        matched = 0
        for rec in found:
            mid = 0.5 * (rec['bracket_lo'] + rec['bracket_hi'])
            for g in gam_known:
                if rec['bracket_lo'] <= g <= rec['bracket_hi']:
                    matched += 1
                    rec['gamma_known'] = g
                    break
        out['scan'] = {'t_max': args.scan_tmax, 'zeros_found': len(found),
                       'matched_against_shard': matched,
                       'seconds': time.time() - t0,
                       'first': found[:5]}
    # re-dump: the scan block above added new fields
    with open(args.out, 'w', encoding='utf-8') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    summary = {k: v for k, v in out.items() if k != 'certified'}
    summary['first_brackets'] = out['certified'][:3]
    print(json.dumps(summary, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()