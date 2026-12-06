"""Hardy-Littlewood coefficients from contour (Cauchy) derivatives of Psi.

Why this file exists
--------------------
The closed-form Hardy-Littlewood coefficients are built from the derivatives
of the Siegel function

    Psi(u) = cos(pi(u^2/2 - u - 1/8)) / cos(pi u),

    C0(a) = Psi(2a)
    C1(a) = -(1/3)(2pi)^{-2} Psi^{(3)}(2a)
    C2(a) =  (1/18)(2pi)^{-4} Psi^{(6)}(2a) + (1/4)(2pi)^{-2} Psi^{(2)}(2a)
    C3(a) = -(1/162)(2pi)^{-6} Psi^{(9)}(2a) - (1/15)(2pi)^{-4} Psi^{(5)}(2a)
                    - (1/8)(2pi)^{-2} Psi^{(1)}(2a)

(our normalisation C_m = C_m_paper / (2 pi)^{m/2}).

Psi is an ENTIRE function.  At every zero u = k + 1/2 of cos(pi u) the
numerator vanishes as well, because (k^2-k)/2 - 1/2 is always a half integer,
so all apparent poles are removable.  Measured with mpmath at 40 dps:

    Psi(1/2) = Psi(3/2) = 0.5
    Psi'(1/2)   = -0.5          Psi''(1/2)  =  1.2333
    Psi^{(3)}(1/2) = -1.2337    Psi^{(9)}(1/2) = -1784.56

The previous table (cert/hl_closed_form.py) obtained the derivatives by
numerical differentiation.  At the removable singularities that is
catastrophic: mpmath.diff(Psi, 1/2, 2) returns -1.99e87 while the true value
is 1.2333.  That is why the old table had to mask the neighbourhoods of
p = 1/4 and p = 3/4 (|cos(2 pi p)| < 0.05) and fall back to a two-coefficient
series there; the mask leaves an O(1e-9) hole in the correction near
t ~ 1e6 and puts jumps into the tabulated C_m at the mask border, which the
order-6 Lagrange interpolation then smears.

Here the derivatives come from Cauchy's integral formula on a circle around
u0, i.e. from the Fourier coefficients of

    f(theta) = Psi(u0 + r e^{i theta}),
    Psi^{(k)}(u0)/k! = (1/2pi) int_0^{2pi} f(theta) e^{-i k theta} dtheta,

which is cancellation free (the contour never passes through a zero of the
denominator) and works uniformly on the whole grid, so no mask is needed.

Usage:
    python3 hl_contour.py --build --npts 1025 --ncoef 4 --out hl_contour_table.json
    python3 hl_contour.py --validate --table hl_contour_table.json --out hl_contour.json
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np

TWO_PI = 2.0 * math.pi


def psi_c(u):
    """Psi(u) = cos(pi(u^2/2-u-1/8))/cos(pi u) for real or complex u."""
    import mpmath as mp
    u = mp.mpc(u)
    return mp.cos(mp.pi * (u * u / 2 - u - mp.mpf(1) / 8)) / mp.cos(mp.pi * u)


def psi_derivs_contour(u0, kmax, dps=40, radius=0.08, ncirc=256):
    """Psi^{(k)}(u0), k = 0..kmax, from Cauchy's formula on a circle.

    Returns a list of mpmath complex numbers.
    """
    import mpmath as mp
    mp.mp.dps = dps
    u0 = mp.mpf(u0)
    r = mp.mpf(radius)
    th = [2 * mp.pi * j / ncirc for j in range(ncirc)]
    f = [psi_c(u0 + r * (mp.cos(t) + mp.j * mp.sin(t))) for t in th]
    out = []
    for k in range(kmax + 1):
        acc = mp.mpc(0)
        for j in range(ncirc):
            acc += f[j] * (mp.cos(k * th[j]) - mp.j * mp.sin(k * th[j]))
        # f(theta) = sum_m c_m r^m e^{i m theta}, c_m = Psi^(m)(u0)/m!,
        # so the k-th Fourier coefficient is c_k r^k and Psi^(k)(u0) = k! a_k / r^k.
        out.append(acc / ncirc * mp.factorial(k) / r ** k)
    return out


def coeffs_from_derivs(d):
    """C0..C3 from the list d = [Psi^(0), ..., Psi^(9)]."""
    import mpmath as mp
    two_pi = 2 * mp.pi
    c0 = d[0]
    c1 = -(mp.mpf(1) / 3) * two_pi ** (-2) * d[3]
    c2 = ((mp.mpf(1) / 18) * two_pi ** (-4) * d[6]
          + (mp.mpf(1) / 4) * two_pi ** (-2) * d[2])
    c3 = (-(mp.mpf(1) / 162) * two_pi ** (-6) * d[9]
          - (mp.mpf(1) / 15) * two_pi ** (-4) * d[5]
          - (mp.mpf(1) / 8) * two_pi ** (-2) * d[1])
    return [c0, c1, c2, c3]


def build_table(npts, ncoef, dps=40, radius=0.08, ncirc=256):
    """C_0..C_{ncoef-1} on a uniform p grid, from the contour derivatives."""
    import mpmath as mp
    mp.mp.dps = dps
    ps = [i / float(npts - 1) for i in range(npts)]
    C = np.zeros((npts, ncoef))
    for i, p in enumerate(ps):
        d = psi_derivs_contour(2 * p, 9, dps=dps, radius=radius, ncirc=ncirc)
        vals = coeffs_from_derivs(d)
        C[i, :] = [float(mp.re(v)) for v in vals[:ncoef]]
    return np.array(ps), C


def validate_derivatives(dps=40):
    """Contour derivatives vs mpmath.diff at points away from the singularities."""
    import mpmath as mp
    mp.mp.dps = dps
    rows = []
    worst = 0.0
    for u0 in (0.3, 0.8, 1.2, 1.7, 2.0):
        d = psi_derivs_contour(u0, 9, dps=dps)
        for k in range(10):
            try:
                ref = mp.diff(lambda x: mp.re(psi_c(x)), mp.mpf(u0), k)
            except Exception:
                continue
            got = mp.re(d[k])
            den = abs(ref) if abs(ref) > 0 else 1.0
            rel = abs(got - ref) / den
            rows.append({"u0": u0, "k": k, "contour": mp.nstr(got, 20),
                         "mpdiff": mp.nstr(ref, 20), "rel_diff": float(rel)})
            worst = max(worst, float(rel))
    return rows, worst


def lagrange(grid, values, x, order=6):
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
    cm = lagrange(grid, C, p, order=order)
    parity = np.where(N % 2 == 1, 1.0, -1.0)
    acc = np.zeros(len(ts))
    for m in range(cm.shape[1]):
        acc += cm[:, m] * u ** (-0.5 * m)
    return parity * u ** -0.25 * acc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--npts", type=int, default=1025)
    ap.add_argument("--ncoef", type=int, default=4)
    ap.add_argument("--dps", type=int, default=40)
    ap.add_argument("--radius", type=float, default=0.08)
    ap.add_argument("--ncirc", type=int, default=256)
    ap.add_argument("--out", default="hl_contour_table.json")
    ap.add_argument("--val-out", default="hl_contour.json")
    args = ap.parse_args()

    if args.build:
        t0 = time.time()
        grid, C = build_table(args.npts, args.ncoef, dps=args.dps,
                              radius=args.radius, ncirc=args.ncirc)
        tab = {"npts": args.npts, "ncoef": args.ncoef, "mask": 0.0,
               "masked_points": 0,
               "grid": [float(x) for x in grid],
               "C": [[float(v) for v in row] for row in C],
               "build_seconds": time.time() - t0,
               "method": "Cauchy contour derivatives of Psi (no mask)",
               "dps": args.dps, "radius": args.radius, "ncirc": args.ncirc,
               "source": "Psi(u)=cos(pi(u^2/2-u-1/8))/cos(pi u); "
                         "O Sullivan arXiv:1811.01130 eqs (1.7),(1.11a-d)"}
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(tab, fh)
        print("table written: %s (%.1fs, masked 0/%d)" % (args.out, tab["build_seconds"], args.npts))
        return

    rows, worst = validate_derivatives(dps=args.dps)
    tab = json.load(open(args.out, encoding="utf-8"))
    grid = np.array(tab["grid"])
    C = np.array(tab["C"])
    out = {"table": args.out, "ncoef": tab["ncoef"], "mask": 0.0,
           "deriv_validation_max_rel_diff": worst,
           "deriv_validation": rows}
    with open(args.val_out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print("max relative difference contour vs mp.diff: %.3e" % worst)
    for r in rows:
        if r["k"] in (0, 3, 9):
            print("  u0=%.1f k=%d contour=%s mpdiff=%s rel=%.2e"
                  % (r["u0"], r["k"], r["contour"], r["mpdiff"], r["rel_diff"]))


if __name__ == "__main__":
    main()
