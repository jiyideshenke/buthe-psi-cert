"""Closed-form Hardy-Littlewood correction with C_0..C_3 and a pole mask.

Background
---------
    Psi(u) = cos(pi(u^2/2 - u - 1/8)) / cos(pi u)     (entire function)
    C0(a) = Psi(2a)
    C1(a) = -(1/3)(2pi)^{-3/2} Psi^{(3)}(2a)
    C2(a) =  (1/18)(2pi)^{-3} Psi^{(6)}(2a) + (1/4)(2pi)^{-1} Psi^{(2)}(2a)
    C3(a) = -(1/162)(2pi)^{-9/2} Psi^{(9)}(2a) - (1/15)(2pi)^{-5/2} Psi^{(5)}(2a)
                    - (1/8)(2pi)^{-1/2} Psi^{(1)}(2a)

with our normalisation C_m = C_m_paper / (2 pi)^{m/2}.

Problem: near p = 1/4 and p = 3/4 the higher coefficients blow up (Psi changes
extremely fast there, its 9th derivative reaches ~1e21), so the finite series
diverges.  The width of the bad window is u^{-1/2}, i.e. |cos(2 pi p)| <~ 0.05
at the smallest height where the correction is used (t = 1e4).  We therefore
mask that window and fall back to the two-coefficient series there (whose
error is the C_2 term, ~2e-9 at t = 1e6 and negligible above).

Usage:  python3 hl_closed_form.py --build --npts 1025 --ncoef 4 --mask 0.05 \
                           --out hl_closed_table.json
        python3 hl_closed_form.py --validate --out hl_closed_table.json
"""

import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

TWO_PI = 2.0 * math.pi


def psi_direct(u):
    """Psi(u) = cos(pi(u^2/2 - u - 1/8)) / cos(pi u); the removable
    singularities at u = 1/2, 3/2 are handled by l Hopital."""
    import mpmath as mp
    u = mp.mpf(u)
    A = mp.pi * (u**2 / 2 - u - mp.mpf(1) / 8)
    den = mp.cos(mp.pi * u)
    if abs(den) < mp.mpf(10) ** (-mp.mp.dps + 10):
        dnum = -mp.pi * (u - 1) * mp.sin(A)
        dden = -mp.pi * mp.sin(mp.pi * u)
        return dnum / dden
    return mp.cos(A) / den


def psi_derivs(u0, kmax, dps=60):
    """Psi^{(j)}(u0) for j = 0..kmax, by high precision numerical differentiation."""
    import mpmath as mp
    mp.mp.dps = dps
    return [mp.diff(psi_direct, mp.mpf(u0), k) for k in range(kmax + 1)]


def build_table(npts, ncoef, nmax_der=9, mask=0.0):
    """C_0..C_{ncoef-1} on a uniform p grid, from the closed forms.

    With mask > 0 the higher coefficients are set to zero wherever
    |cos(2 pi p)| < mask (the divergence window around p = 1/4, 3/4).
    """
    import mpmath as mp
    mp.mp.dps = 60
    ps = [i / float(npts - 1) for i in range(npts)]
    C = np.zeros((npts, ncoef))
    masked = 0
    for i, p in enumerate(ps):
        bad = (mask > 0.0) and (abs(math.cos(TWO_PI * p)) < mask)
        if bad:
            masked += 1
            d = psi_derivs(2 * p, 3)
            C[i, 0] = float(mp.re(d[0]))
            if ncoef > 1:
                C[i, 1] = float(mp.re(-(mp.mpf(1) / 3) * (2 * mp.pi) ** mp.mpf("-2") * d[3]))
            continue
        d = psi_derivs(2 * p, nmax_der)
        c0 = d[0]
        c1 = -(mp.mpf(1) / 3) * (2 * mp.pi) ** mp.mpf("-2") * d[3]
        c2 = ((mp.mpf(1) / 18) * (2 * mp.pi) ** mp.mpf("-4") * d[6]
              + (mp.mpf(1) / 4) * (2 * mp.pi) ** mp.mpf("-2") * d[2])
        c3 = (-(mp.mpf(1) / 162) * (2 * mp.pi) ** mp.mpf("-6") * d[9]
              - (mp.mpf(1) / 15) * (2 * mp.pi) ** mp.mpf("-4") * d[5]
              - (mp.mpf(1) / 8) * (2 * mp.pi) ** mp.mpf("-2") * d[1])
        vals = [c0, c1, c2, c3][:ncoef]
        C[i, :] = [float(mp.re(v)) for v in vals]
    return np.array(ps), C, masked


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


def main_sum(ts):
    ts = np.atleast_1d(np.asarray(ts, dtype=np.float64))
    N = int(math.floor(math.sqrt(float(ts.max()) / TWO_PI)))
    n = np.arange(1, N + 1, dtype=np.float64)
    th = (0.5 * ts * np.log(ts / TWO_PI) - 0.5 * ts - math.pi / 8
          + 1.0 / (48.0 * ts) + 7.0 / (5760.0 * ts ** 3))
    ph = th[:, None] - ts[:, None] * np.log(n)[None, :]
    ns = np.floor(np.sqrt(ts / TWO_PI)).astype(np.int64)
    vals = np.where(n[None, :] <= ns[:, None], n[None, :] ** -0.5 * np.cos(ph), 0.0)
    return 2.0 * vals.sum(axis=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--npts", type=int, default=1025)
    ap.add_argument("--ncoef", type=int, default=4)
    ap.add_argument("--mask", type=float, default=0.05)
    ap.add_argument("--out", default="hl_closed_table.json")
    ap.add_argument("--val-out", default="hl_closed_form.json")
    args = ap.parse_args()
    if args.build:
        t0 = time.time()
        grid, C, masked = build_table(args.npts, args.ncoef, mask=args.mask)
        tab = {"npts": args.npts, "ncoef": args.ncoef, "mask": args.mask,
               "masked_points": masked,
               "grid": [float(x) for x in grid],
               "C": [[float(v) for v in row] for row in C],
               "build_seconds": time.time() - t0,
               "source": "Psi(u)=cos(pi(u^2/2-u-1/8))/cos(pi u); O Sullivan arXiv:1811.01130 eqs (1.7),(1.11a-d)"}
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(tab, fh)
        print("table written: %s (%.1fs, masked %d/%d)"
              % (args.out, tab["build_seconds"], masked, args.npts))
        return
    tab = json.load(open(args.out, encoding="utf-8"))
    grid = np.array(tab["grid"])
    C = np.array(tab["C"])
    out = {"table": args.out, "ncoef": tab["ncoef"], "mask": tab.get("mask")}
    import mpmath as mp
    mp.mp.dps = 40
    pts = []
    for k in range(4, 12):
        for j in range(4):
            pts.append(10.0 ** (k + (j + 0.5) / 4.0))
    rows = []
    for t in pts:
        tt = mp.mpf(t)
        s = mp.mpc(mp.mpf(1) / 2, tt)
        if tt >= 10000:
            try:
                z = mp.mp.rs_zeta(s)
            except Exception:
                z = mp.zeta(s)
        else:
            z = mp.zeta(s)
        g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
        th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
        ref = float(mp.re(mp.exp(mp.j * th) * z))
        corr = float(correction(np.array([t]), grid, C)[0])
        ms = float(main_sum(np.array([t]))[0])
        rows.append({"t": t, "abs_err_closed": abs(ms + corr - ref),
                     "err_times_t^0.25": abs(ms + corr - ref) * t ** 0.25,
                     "abs_err_nocorr": abs(ms - ref)})
    out["rows"] = rows
    out["max_abs_err_closed"] = max(r["abs_err_closed"] for r in rows)
    out["max_abs_err_nocorr"] = max(r["abs_err_nocorr"] for r in rows)
    with open(args.val_out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=2))
    for r in rows:
        print("t=%12.4g  err_closed=%.4e  err_nocorr=%.4e"
              % (r["t"], r["abs_err_closed"], r["abs_err_nocorr"]))


if __name__ == "__main__":
    main()
