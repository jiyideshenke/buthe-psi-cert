"""Independent check of Psi's derivatives at the removable singularities.

The notes quote Psi'(1/2), Psi''(1/2), Psi^(3)(1/2), Psi^(9)(1/2) and
Psi^(11)(1/2) as measured with mpmath.diff at u = 1/2.  But mpmath.diff is
exactly the method that was shown to fail at a removable singularity
(diff(Psi, 1/2, 2) returned -1.99e87 while the true value is ~1.23), so
those numbers must not be trusted.

Here the derivatives are obtained by three independent routes:

  A. the Cauchy-contour method of cert/hl_contour.py,
  B. a local polynomial fit of Psi(1/2 + k h) (k = -4..4, h = 1e-3),
     whose coefficients give the Taylor derivatives at 1/2,
  C. mpmath.diff (reported for the record, not trusted).

Usage: python3 psi_derivs_at_singularity.py [--out psi_singularity.json]
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))

import hl_contour as HC


def fit_derivatives(u0, h=1e-2, radius=12, deg=11):
    """Taylor derivatives at u0 from an exact polynomial fit of Psi(u0 + k h)."""
    import mpmath as mp
    mp.mp.dps = 50
    xs = []
    ys = []
    for k in range(-radius, radius + 1):
        x = mp.mpf(k) * mp.mpf(h)
        xs.append(x)
        ys.append(HC.psi_c(mp.mpf(u0) + x))
    # normal equations V^T V c = V^T y, solved in mpmath at the working
    # precision (mpmath has no polyfit)
    m = len(xs)
    V = mp.matrix(m, deg + 1)
    for i in range(m):
        for j in range(deg + 1):
            V[i, j] = xs[i] ** j
    Vt = V.T
    A = Vt * V
    b = Vt * mp.matrix([ys[i] for i in range(m)])
    c = mp.lu_solve(A, b)
    return [mp.factorial(j) * c[j] for j in range(deg + 1)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="psi_singularity.json")
    ap.add_argument("--dps", type=int, default=40)
    args = ap.parse_args()
    import mpmath as mp

    rows = []
    for u0 in (mp.mpf('0.5'), mp.mpf('1.5')):
        cont = HC.psi_derivs_contour(u0, 11, dps=args.dps)
        fit = fit_derivatives(u0)
        for k in range(12):
            try:
                dref = mp.diff(lambda x: mp.re(HC.psi_c(x)), u0, k)
            except Exception:
                dref = None
            rows.append({"u0": str(u0), "k": k,
                         "contour": mp.nstr(mp.re(cont[k]), 25),
                         "fit": mp.nstr(mp.re(fit[k]), 25),
                         "mpdiff": mp.nstr(dref, 25) if dref is not None else None,
                         "contour_minus_fit": float(abs(mp.re(cont[k]) - mp.re(fit[k])))})
            print("u0=%s k=%2d contour=%s  fit=%s  mpdiff=%s  |c-f|=%.3e"
                  % (u0, k, mp.nstr(mp.re(cont[k]), 20), mp.nstr(mp.re(fit[k]), 20),
                     mp.nstr(dref, 20) if dref is not None else "n/a",
                     rows[-1]["contour_minus_fit"]), flush=True)

    out = {"rows": rows,
           "max_contour_minus_fit": max(r["contour_minus_fit"] for r in rows)}
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
