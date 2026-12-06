"""Validation of the self-produced psi_{c,eps} pipeline (Büthe's method).

Three independent computations are compared at a few x:

  (1) psi(x)            : exact, from a sieve (sum of log p over p^m <= x);
  (2) psi_{c,eps}(x)    : from the definition, i.e. the prime sum with the
                           smoothing kernel phi_{x,c,eps};
  (3) psi_{c,eps}(x)    : from Büthe's explicit formula over the zeros
                           (cert/buthe_psi_ce.py), using our own zero list.

Büthe's Proposition p:psi-psice states

    psi(x) = psi_{c,eps}(x) - sum_{e^{-eps}x < p^m < e^eps x} M_{x,c,eps}(p^m)/m

and Proposition p:exp-form gives the explicit formula with an error
Theta(8 eps |log eps|); dropping the zeros with |Im(rho)| > c/eps is bounded
by Proposition s:psi-zsum-remainder.

Usage: python3 validate_psi_ce.py --zeros gb_6e4_zeros.npy --out validate_psi_ce.json
"""

import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import buthe_psi_ce as B


def sieve_psi(x, limit=None):
    """Exact psi(x) = sum_{p^m <= x} log p, plus all primes <= limit."""
    if limit is None:
        limit = x
    lim = int(limit)
    is_prime = np.ones(lim + 1, dtype=bool)
    is_prime[:2] = False
    for i in range(2, int(math.isqrt(lim)) + 1):
        if is_prime[i]:
            is_prime[i * i::i] = False
    primes = np.nonzero(is_prime)[0]
    xi = int(x)
    total = 0.0
    for p in primes:
        pk = float(p)
        while pk <= xi:
            total += math.log(int(p))
            pk *= float(p)
    return total, primes


def all_powers(x, eps, primes):
    """All prime powers p^m <= x e^{eps} (the bulk of psi_{c,eps}'s sum)."""
    hi = x * math.exp(eps)
    out = []
    for p in primes:
        p = int(p)
        pk = float(p)
        m = 1
        while pk <= hi:
            out.append((pk, m, p))
            pk *= float(p)
            m += 1
            if m > 40:
                break
    return out


def primes_near(x, eps, primes):
    """Prime powers p^m in (e^{-eps} x, e^{eps} x]."""
    lo = x * math.exp(-eps)
    hi = x * math.exp(eps)
    out = []
    for p in primes:
        p = int(p)
        if p * p < lo:
            # p^2 may still be in the window only if p <= sqrt(hi)
            if p > math.sqrt(hi):
                continue
        pk = float(p)
        m = 1
        while pk <= hi:
            if pk > lo:
                out.append((pk, m, p))
            pk *= float(p)
            m += 1
            if m > 40:
                break
    return out


def phi_ce(x, c, eps, t):
    """phi_{x,c,eps}(t) = lambda^{-1} int_0^{log x} e^{y/2} eta(t-y) dy."""
    import mpmath as mp
    mp.mp.dps = 30
    lam = mp.mpf(B.lambda_ce(c, eps))
    lx = mp.log(mp.mpf(x))
    u_lo = max(mp.mpf(-eps), t - lx)
    u_hi = min(mp.mpf(eps), t)
    if u_hi <= u_lo:
        return mp.mpf(0)
    val = mp.quad(lambda u: mp.exp((t - u) / 2) * B.eta_part(c, eps, u), [u_lo, u_hi])
    return val / lam


def psi_ce_from_primes(x, c, eps, powers):
    """psi_{c,eps}(x) from its definition (prime sum with phi_{x,c,eps})."""
    import mpmath as mp
    mp.mp.dps = 30
    total = mp.mpf(0)
    bulk = mp.mpf(0)
    win = mp.mpf(0)
    lo = x * math.exp(-eps)
    for pk, m, p in powers:
        t = m * mp.log(mp.mpf(pk))
        term = mp.log(mp.mpf(p)) / mp.sqrt(mp.mpf(pk)) * phi_ce(x, c, eps, t)
        total += term
        if pk <= lo:
            bulk += term
        else:
            win += term
    print("    [prime path] bulk=%.10e window=%.10e total=%.10e"
          % (float(bulk), float(win), float(total)))
    return total


def m_sum_diagnostic(x, c, eps, powers):
    """Per prime power: direct correction D(p^m) vs M_{x,c,eps}(p^m)/m."""
    import mpmath as mp
    mp.mp.dps = 30
    rows = []
    for pk, m, p in powers:
        t = m * mp.log(mp.mpf(pk))
        phi = phi_ce(x, c, eps, t)
        logp = mp.log(mp.mpf(p))
        D = logp / mp.sqrt(mp.mpf(pk)) * phi - (logp if pk <= x else mp.mpf(0))
        M = B.M_x_ce(x, c, eps, pk)
        rows.append({"pk": float(pk), "m": m, "D": float(D),
                     "M_over_m": float(M / m), "phi": float(phi),
                     "D_minus_M_over_m": float(D - M / m)})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zeros", default="gb_6e4_zeros.npy")
    ap.add_argument("--xs", default="1000000,10000000,100000000")
    ap.add_argument("--out", default="validate_psi_ce.json")
    args = ap.parse_args()
    import mpmath as mp

    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, args.zeros)
    if path.endswith('.npz'):
        d = np.load(path)
        g = np.asarray(d['gamma'], dtype=np.float64)
    else:
        g = np.load(path)
    g = np.asarray(g, dtype=np.float64).ravel()
    g = g[np.isfinite(g)]
    g.sort()
    print("zeros loaded: %d, range [%.6f, %.6f]" % (len(g), g[0], g[-1]), flush=True)

    rows = []
    for x in [float(v) for v in args.xs.split(",")]:
        c, eps = B.buthe_params(x)
        T = c / eps
        psi_exact, primes = sieve_psi(x, limit=math.ceil(x * math.exp(eps)))
        powers = primes_near(x, eps, primes)
        val_zeros, tail, nused = B.psi_ce_from_zeros(x, c, eps, g, T=T)
        val_primes = psi_ce_from_primes(x, c, eps, all_powers(x, eps, primes))
        m_sum = mp.mpf(0)
        for pk, m, p in powers:
            m_sum += B.M_x_ce(x, c, eps, pk) / m
        ident = psi_exact - float(val_zeros) + float(m_sum)
        diag = m_sum_diagnostic(x, c, eps, powers)
        diag_max = max((abs(d["D_minus_M_over_m"]) for d in diag), default=0.0)
        diag_sum_D = sum(d["D"] for d in diag)
        diag_sum_M = sum(d["M_over_m"] for d in diag)
        rows.append({"x": x, "c": c, "eps": eps, "T": c / eps,
                     "zeros_used": nused,
                     "psi_exact": psi_exact,
                     "psi_ce_from_zeros": float(val_zeros),
                     "psi_ce_from_primes": float(val_primes),
                     "M_sum": float(m_sum),
                     "explicit_formula_error": float(abs(val_zeros - val_primes)),
                     "tail_bound": float(tail),
                     "identity_residual": ident,
                     "identity_residual_over_psi": ident / psi_exact,
                     "prime_powers_in_window": len(powers),
                     "m_diag_max_abs_D_minus_M_over_m": diag_max,
                     "m_diag_sum_D": diag_sum_D,
                     "m_diag_sum_M_over_m": diag_sum_M})
        print("x=%.3g c=%.3f eps=%.4e T=%.4g zeros=%d | psi=%.10e "
              "| psi_ce(zeros)=%.10e psi_ce(primes)=%.10e M_sum=%.4e "
              "| explicit_formula_error=%.4e | identity residual=%.4e "
              "(rel %.2e) | tail bound=%.3e | sum D=%.4e sum M/m=%.4e max|D-M/m|=%.3e"
              % (x, c, eps, c / eps, nused, psi_exact,
                 float(val_zeros), float(val_primes), float(m_sum),
                 rows[-1]["explicit_formula_error"], ident,
                 rows[-1]["identity_residual_over_psi"], float(tail),
                 diag_sum_D, diag_sum_M, diag_max), flush=True)

    out = {"zeros": args.zeros, "rows": rows,
           "max_explicit_formula_error": max(r["explicit_formula_error"] for r in rows),
           "max_identity_residual": max(abs(r["identity_residual"]) for r in rows)}
    with open(os.path.join(here, args.out), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
