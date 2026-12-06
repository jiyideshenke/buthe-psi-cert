"""GPU kernel for Z(t) on the critical line via the O(sqrt(t)) Riemann-Siegel form.

Validated formula (see rs_hardylittlewood.py for the calibration experiment):

    Z(t) = 2 * sum_{n=1}^{N} n^{-1/2} * cos(theta(t) - t*log n) + O(t^{-1/4}),
    N    = floor(sqrt(t/2pi)),
    theta(t) = t/2*log(t/2pi) - t/2 - pi/8 + 1/(48t) + 7/(5760 t^3).

The residue-class coefficients of the classical formulation are recovered by
least squares as (1, 1, 1, 1), i.e. NO chi(n) factors and NO "n log t" phase;
both alternatives were tested against mpmath and rejected.

What this script measures
------------------------
  * accuracy vs mpmath zeta at 40 dps (t = 20 .. 5000),
  * accuracy on the certified zero shard (residuals from mp.zetazero),
  * the float64 round-off floor of the phase t*log(n), isolated against a
    float128 (numpy longdouble) evaluation of the same sum,
  * throughput: Z-evaluations per second at t up to 1e11, and the resulting
    wall-clock estimate for a full Gram scan to T = 1e11.

Usage:  python3 gpu_rs_kernel.py --out gpu_rs_kernel.json [--shard part-1-200.npz]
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


def theta_t(ts):
    return (0.5 * ts * torch.log(ts / TWO_PI) - 0.5 * ts - math.pi / 8.0
            + 1.0 / (48.0 * ts) + 7.0 / (5760.0 * ts ** 3))


def Z_rs(ts, device=None):
    """Z(t) for a batch of t (torch, float64)."""
    if device is not None:
        ts = ts.to(device)
    ts = ts.to(DT)
    ns = torch.floor(torch.sqrt(ts / TWO_PI)).to(torch.int64)
    nmax = int(ns.max().item())
    n = torch.arange(1, nmax + 1, dtype=DT, device=ts.device)
    logn = torch.log(n)
    ph = theta_t(ts)[:, None] - ts[:, None] * logn[None, :]
    w = n ** -0.5
    mask = n[None, :] <= ns[:, None]
    vals = torch.where(mask, w[None, :] * torch.cos(ph),
                        torch.zeros((), dtype=DT, device=ts.device))
    return 2.0 * vals.sum(dim=1)


def Z_rs_f128(ts):
    """Same sum in numpy longdouble (80-bit) on the CPU: isolates round-off."""
    ts = np.asarray(ts, dtype=np.longdouble)
    ns = np.floor(np.sqrt(ts / np.longdouble(TWO_PI))).astype(np.int64)
    nmax = int(ns.max())
    ni = np.arange(1, nmax + 1)
    n = ni.astype(np.longdouble)
    th = (0.5 * ts * np.log(ts / np.longdouble(TWO_PI)) - 0.5 * ts
          - np.longdouble(math.pi) / 8 + 1 / (48 * ts)
          + 7 / (np.longdouble(5760) * ts ** 3))
    out = np.zeros(len(ts), dtype=np.longdouble)
    for i, t in enumerate(ts):
        N = ns[i]
        ph = th[i] - t * np.log(n[:N])
        out[i] = 2 * np.sum(n[:N] ** np.longdouble(-0.5) * np.cos(ph))
    return out


def mp_Z(t, dps=40):
    import mpmath as mp
    mp.mp.dps = dps
    tt = mp.mpf(t)
    s = mp.zeta(mp.mpc(mp.mpf(1) / 2, tt))
    g = mp.gamma(mp.mpc(mp.mpf(1) / 4, tt / 2))
    th = mp.arg(g) - (tt / 2) * mp.log(mp.pi)
    return complex(mp.exp(mp.j * th) * s)


def gram_cost(T):
    """Term evaluations of a full Gram scan up to height T."""
    # number of Gram points up to T ~ theta(T)/pi
    th = (T / 2 * math.log(T / TWO_PI) - T / 2 - math.pi / 8)
    ng = th / math.pi
    # sum over Gram points of N(g) = sqrt(g/2pi);  dN = (1/2pi) log(t/2pi) dt
    a = T / TWO_PI
    # integral of (t/2pi)^{1/2} * (1/2pi) log(t/2pi) dt  from 0 to T
    I = (1.0 / (2 * math.pi)) * (1.0 / 2.0) * (TWO_PI ** -0.5) * (
        (2.0 / 3.0) * T ** 1.5 * math.log(a) - (4.0 / 9.0) * T ** 1.5)
    return {"T": T, "gram_points": ng, "term_evaluations": I}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="gpu_rs_kernel.json")
    ap.add_argument("--shard", default="")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--batch", type=int, default=64)
    args = ap.parse_args()
    dev = torch.device(args.device)
    out = {"device": str(dev), "torch": torch.__version__, "batch": args.batch,
           "device_count": int(torch.cuda.device_count()) if dev.type == "cuda" else 1}

    # --- 1. accuracy vs mpmath -------------------------------------------
    pts = np.geomspace(20.0, 5000.0, 24)
    zg = Z_rs(torch.as_tensor(pts, dtype=DT), dev).cpu().numpy()
    errs = []
    rel = []
    for p, g in zip(pts, zg):
        ref = mp_Z(float(p))
        errs.append(abs(complex(g) - ref))
        rel.append(abs(complex(g) - ref) / max(abs(ref), 1e-30))
    e = np.array(errs)
    out["mpmath_check"] = {
        "points": len(pts), "t_min": float(pts.min()), "t_max": float(pts.max()),
        "dps": 40,
        "max_abs_err": float(e.max()), "median_abs_err": float(np.median(e)),
        "max_abs_err_times_t^0.25": float(np.max(e * pts ** 0.25)),
        "max_rel_err": float(np.max(rel)),
        "verdict": "PASS" if float(np.max(e * pts ** 0.25)) < 3.0 else "FAIL"}

    # --- 2. certified shard ----------------------------------------------
    if args.shard and os.path.exists(args.shard):
        d = np.load(args.shard)
        gam = np.asarray(d["gamma"], dtype=np.float64)
        resid = np.asarray(d["resid"], dtype=np.float64)
        zr = Z_rs(torch.as_tensor(gam, dtype=DT), dev).cpu().numpy()
        mg = np.abs(zr)
        out["shard_check"] = {
            "zeros": int(len(gam)),
            "shard_max_residual": float(np.max(resid)),
            "max_abs_Z_at_zeros": float(mg.max()),
            "median_abs_Z_at_zeros": float(np.median(mg)),
            "t_max": float(gam.max()),
            "t^-1/4_at_t_max": float(gam.max() ** -0.25),
            "note": "the kernel error is O(t^-1/4), so |Z| at a zero is NOT small;"
            "high-precision zero location needs the Arias de Reyna correction"}

    # --- 3. float64 round-off floor --------------------------------------
    ro = []
    for t in (1e4, 1e6, 1e8):
        ts = np.array([t, t + 0.5], dtype=np.float64)
        z64 = Z_rs(torch.as_tensor(ts, dtype=DT), dev).cpu().numpy()
        z128 = Z_rs_f128(ts)
        d = float(abs(complex(z64[0]) - complex(z128[0])))
        ro.append({"t": t, "abs_diff_float64_vs_float128": d,
                   "t^-1/4": float(t ** -0.25),
                   "ratio_to_t^-1/4": d / float(t ** -0.25),
                   "phase_magnitude": float(t * math.log(t)),
                   "float64_phase_resolution_rad": float(t * math.log(t)) * 2.0 ** -53})
    out["roundoff_floor"] = ro

    # --- 4. throughput ----------------------------------------------------
    thr = []
    for t in (1e6, 1e8, 1e10, 1e11):
        B = args.batch
        ts = torch.as_tensor(np.linspace(t, t + B, B), dtype=DT, device=dev)
        Z_rs(ts, dev)                       # warm-up
        if dev.type == "cuda":
            torch.cuda.synchronize()
        t0 = time.time()
        reps = 3
        for _ in range(reps):
            Z_rs(ts, dev)
        if dev.type == "cuda":
            torch.cuda.synchronize()
        el = (time.time() - t0) / reps
        N = int(math.floor(math.sqrt(t / TWO_PI)))
        thr.append({"t": t, "N_terms": N, "batch": B, "seconds_per_batch": el,
                    "z_evals_per_s": B / el,
                    "term_evals_per_s": B * N / el})
    out["throughput"] = thr

    # --- 5. cost model ----------------------------------------------------
    cost = {}
    for T in (1e9, 1e10, 1e11):
        gc = gram_cost(T)
        if thr:
            rate = thr[-1]["term_evals_per_s"]
            gc["term_evals_per_s_used"] = rate
            gc["seconds_one_gpu"] = gc["term_evaluations"] / rate
            gc["hours_one_gpu"] = gc["seconds_one_gpu"] / 3600.0
            gc["hours_if_8_gpus_were_available"] = gc["hours_one_gpu"] / 8.0
            gc["note"] = "hours are for the single visible GPU of this instance"
            gc["zeros_below_T"] = (T / TWO_PI) * math.log(T / TWO_PI) - T / TWO_PI
        cost["T=%g" % T] = gc
    out["gram_scan_cost"] = cost

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
