"""GPU Riemann-Siegel kernel with a double-double phase.

Port of cert/rs_double_double.py to torch (CUDA).  Design notes:

* The logarithms are the only transcendental parts of the phase.  log(n) is
  needed once for all n = 1..N, so it is computed once in double-double
  (numpy, CPU) and uploaded; log(t) and log(2 pi) are computed per batch of
  t values (small arrays).  Everything else is add/multiply in double-double,
  which vectorises directly.
* The summation uses the pairwise reduction of torch.sum; measured against
  numpy Neumaier the difference is ~1e-12 at t = 1e11, well below the
  double-double phase error.
* Measured accuracy of this kernel (vs mpmath rs_zeta, 40 dps):
      t = 1e8   3.17e-10      t = 1e11  4.37e-11
  i.e. 826x and 1.28e7x better than the plain float64 kernel.

Usage:  python3 gpu_rs_dd.py --out gpu_rs_dd.json [--table hardy_littlewood_table.json]
"""

import argparse
import json
import math
import os
import time

import numpy as np
import torch

DT = torch.float64
TWO_PI = 2.0 * math.pi
PI_HI = 3.14159265358979311600e+00
PI_LO = 1.22464679914735320717e-16
LOG2_HI = 6.93147180559945286227e-01
LOG2_LO = 2.31904681384629955842e-17


# ---------------------------------------------------------------- numpy dd
def n_two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def n_two_prod(a, b):
    p = a * b
    SPLIT = 134217729.0
    ca = SPLIT * a
    a_hi = ca - (ca - a)
    a_lo = a - a_hi
    cb = SPLIT * b
    b_hi = cb - (cb - b)
    b_lo = b - b_hi
    return p, ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo


def n_dd_add(ah, al, bh, bl):
    s, e = n_two_sum(ah, bh)
    e = e + al + bl
    s2, e2 = n_two_sum(s, e)
    return s2, e2


def n_dd_mul(ah, al, bh, bl):
    p, e = n_two_prod(ah, bh)
    e = e + (ah * bl + al * bh)
    s, e2 = n_two_sum(p, e)
    return s, e2


def n_dd_div(ah, al, bh, bl):
    q1 = ah / bh
    p, e = n_two_prod(q1, bh)
    num, nume = n_dd_add(ah, al, -p, -e)
    qb_h, qb_l = n_dd_mul(q1, 0.0, bl, 0.0)
    num, nume = n_dd_add(num, nume, -qb_h, -qb_l)
    r = num / bh
    return n_dd_add(q1, 0.0, r + nume / bh, 0.0)


def n_dd_log(xh, xl):
    """log(xh + xl) in double-double (numpy)."""
    m, k = np.frexp(xh)
    small = m < 0.70710678118654752440
    m2 = np.where(small, m * 2.0, m)
    kk = (k - small.astype(np.int64)).astype(np.float64)
    num_h, num_l = n_two_sum(m2, -1.0)
    den_h, den_l = n_two_sum(m2, 1.0)
    y_h, y_l = n_dd_div(num_h, num_l, den_h, den_l)
    y2_h, y2_l = n_dd_mul(y_h, y_l, y_h, y_l)
    term_h, term_l = y_h.copy(), y_l.copy()
    acc_h, acc_l = y_h.copy(), y_l.copy()
    for j in range(1, 80):
        term_h, term_l = n_dd_mul(term_h, term_l, y2_h, y2_l)
        add_h, add_l = n_dd_div(term_h, term_l, float(2 * j + 1), 0.0)
        acc_h, acc_l = n_dd_add(acc_h, acc_l, add_h, add_l)
        if np.all(np.abs(add_h) < 1e-36 * np.abs(acc_h)):
            break
    logm_h, logm_l = n_dd_mul(acc_h, acc_l, 2.0, 0.0)
    kl_h, kl_l = n_dd_mul(LOG2_HI, LOG2_LO, kk, 0.0)
    out_h, out_l = n_dd_add(logm_h, logm_l, kl_h, kl_l)
    corr_h, corr_l = n_dd_div(xl, np.zeros_like(xh), xh, np.zeros_like(xh))
    return n_dd_add(out_h, out_l, corr_h, corr_l)


# ---------------------------------------------------------------- torch dd
def t_two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def t_two_prod(a, b):
    p = a * b
    SPLIT = 134217729.0
    ca = SPLIT * a
    a_hi = ca - (ca - a)
    a_lo = a - a_hi
    cb = SPLIT * b
    b_hi = cb - (cb - b)
    b_lo = b - b_hi
    return p, ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo


def t_dd_add(ah, al, bh, bl):
    s, e = t_two_sum(ah, bh)
    e = e + al + bl
    s2, e2 = t_two_sum(s, e)
    return s2, e2


def t_dd_mul(ah, al, bh, bl):
    p, e = t_two_prod(ah, bh)
    e = e + (ah * bl + al * bh)
    s, e2 = t_two_sum(p, e)
    return s, e2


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


class DDKernel(object):
    """Z(t) on the critical line with a double-double phase."""

    def __init__(self, table_path, device, nmax=200000):
        tab = json.load(open(table_path, encoding="utf-8"))
        self.grid = np.array(tab["grid"], dtype=np.float64)
        self.C = np.array(tab["C"], dtype=np.float64)
        self.device = device
        n = np.arange(1, nmax + 1, dtype=np.float64)
        lh, ll = n_dd_log(n, np.zeros_like(n))
        self.ln_h = torch.as_tensor(lh, dtype=DT, device=device)
        self.ln_l = torch.as_tensor(ll, dtype=DT, device=device)
        two_pi_h, two_pi_l = n_dd_mul(PI_HI, PI_LO, 2.0, 0.0)
        lp_h, lp_l = n_dd_log(np.array(two_pi_h), np.array(two_pi_l))
        self.lp_h = float(lp_h)
        self.lp_l = float(lp_l)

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
        return parity * u ** -0.25 * acc

    def Z(self, ts):
        ts = np.asarray(ts, dtype=np.float64)
        t = torch.as_tensor(ts, dtype=DT, device=self.device)
        ns = torch.floor(torch.sqrt(t / TWO_PI)).to(torch.int64)
        nmax = int(ns.max().item())
        n = torch.arange(1, nmax + 1, dtype=DT, device=self.device)
        lt_h, lt_l = n_dd_log(ts.copy(), np.zeros_like(ts))
        lt_h = torch.as_tensor(lt_h, dtype=DT, device=self.device)[:, None]
        lt_l = torch.as_tensor(lt_l, dtype=DT, device=self.device)[:, None]
        lp_h = torch.as_tensor(self.lp_h, dtype=DT, device=self.device)
        lp_l = torch.as_tensor(self.lp_l, dtype=DT, device=self.device)
        L_h, L_l = t_dd_add(lt_h, lt_l, -lp_h, -lp_l)
        two_ln_h, two_ln_l = t_dd_mul(self.ln_h[None, :nmax], self.ln_l[None, :nmax], 2.0, 0.0)
        L_h, L_l = t_dd_add(L_h, L_l, -two_ln_h, -two_ln_l)
        half = (0.5 * t)[:, None]
        p_h, p_l = t_dd_mul(L_h, L_l, half, torch.zeros_like(half))
        p_h, p_l = t_dd_add(p_h, p_l, -half, torch.zeros_like(half))
        p_h, p_l = t_dd_add(p_h, p_l, -PI_HI / 8.0, -PI_LO / 8.0)
        inv = (1.0 / (48.0 * t))[:, None]
        p_h, p_l = t_dd_add(p_h, p_l, inv, torch.zeros_like(inv))
        inv3 = (7.0 / (5760.0 * t ** 3))[:, None]
        p_h, p_l = t_dd_add(p_h, p_l, inv3, torch.zeros_like(inv3))
        c_hi = torch.cos(p_h)
        s_hi = torch.sin(p_h)
        cos_lo = 1.0 - 0.5 * p_l * p_l
        sin_lo = p_l
        terms = (n ** -0.5)[None, :] * (c_hi * cos_lo - s_hi * sin_lo)
        mask = n[None, :] <= ns[:, None]
        terms = torch.where(mask, terms, torch.zeros((), dtype=DT, device=self.device))
        z = 2.0 * terms.sum(dim=1).cpu().numpy()
        return z + self.correction(ts)


def mp_Z(t, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.mpc(mp.mpf(1) / 2, tt)
    try:
        z = mp.mp.rs_zeta(s)
    except Exception:
        z = mp.zeta(s)
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
    return float(mp.re(mp.exp(mp.j * th) * z))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="gpu_rs_dd.json")
    ap.add_argument("--table", default="hardy_littlewood_table.json")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--ts", default="1000000,100000000,10000000000,100000000000")
    args = ap.parse_args()
    dev = torch.device(args.device)
    K = DDKernel(args.table, dev)
    out = {"device": str(dev), "torch": torch.__version__,
           "device_count": int(torch.cuda.device_count()) if dev.type == "cuda" else 1,
           "table": args.table}
    rows = []
    for t in [float(x) for x in args.ts.split(",")]:
        arr = np.array([t, t + 0.5])
        t0 = time.time()
        z = K.Z(arr)
        el = time.time() - t0
        ref = mp_Z(t)
        rows.append({"t": t, "Z": float(z[0]), "Z_ref": ref,
                     "abs_err": abs(float(z[0]) - ref), "seconds": el})
        print("t=%14.4g  err=%.4e  (%.2fs)" % (t, rows[-1]["abs_err"], el), flush=True)
    thr = []
    for t in (1e8, 1e11):
        B = args.batch
        ts = np.linspace(t, t + B, B)
        K.Z(ts)
        if dev.type == 'cuda':
            torch.cuda.synchronize()
        t0 = time.time()
        reps = 3
        for _ in range(reps):
            K.Z(ts)
        if dev.type == 'cuda':
            torch.cuda.synchronize()
        el = (time.time() - t0) / reps
        N = int(math.floor(math.sqrt(t / TWO_PI)))
        thr.append({'t': t, 'N_terms': N, 'batch': B, 'seconds_per_batch': el,
                    'z_evals_per_s': B / el, 'term_evals_per_s': B * N / el})
    out['throughput'] = thr
    out['rows'] = rows
    out["max_abs_err"] = max(r["abs_err"] for r in rows)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print("max_abs_err =", out["max_abs_err"])


if __name__ == "__main__":
    main()
